//
// Copyright (c) 2005 Rigaku/MSC, Inc.
//
// RESTRICTED RIGHTS NOTICE SHORT FORM (JUNE 1987)
//
// Use, reproduction, or disclosure is subject to restrictions set
// forth in Contract No. W-31-109-ENG-38 and Contract No.
// 943072401 with the University of Chicago, Operator of
// Argonne National Laboratory.
//
// CoreSocket.cpp       Initial author: John Edwards  13-May-2005
// This file contains the member functions of class CDTCoreSocket

/*
 *
 * Copyright (C) 2014 Rigaku Americas Corporation
 *                    9009 New Trails Drive
 *                    The Woodlands, TX, USA  77381
 *
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *    * Redistributions of source code must retain the above copyright
 *      notice(s), this list of conditions and the following disclaimer.
 *    * Redistributions in binary form must reproduce the above copyright
 *      notice(s), this list of conditions and the following disclaimer in the
 *      documentation and/or other materials provided with the distribution.
 *    * Neither the name of the Rigaku Americas Corporation nor the 
 *      names of its contributors may be used to endorse or promote products
 *      derived from this software without specific prior written permission.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
 * AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
 * IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
 * ARE DISCLAIMED. IN NO EVENT SHALL RIGAKU AMERICAS CORPORATION BE LIABLE 
 * FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
 * DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
 * SERVICES; LOSS OF USE, DATA OR PROFITS; OR BUSINESS INTERUPTION) HOWEVER
 * CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
 * LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY
 * OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
 * DAMAGE.
 *
*/

#include "DTCoreSocket.h"

#include <arpa/inet.h>
#include <cerrno>
#include <cstring>
#include <netdb.h>
#include <netinet/in.h>
#include <poll.h>
#include <string>
#include <sys/socket.h>
#include <sys/types.h>
#include <unistd.h>

namespace {

std::string FormatErrno(const char* prefix, int err)
{
     std::string msg(prefix);
     msg += ": ";
     msg += std::strerror(err);
     return msg;
}

bool SendAll(int fd, const char* data, size_t len, std::string& lastError)
{
     size_t totalSent = 0;
     while (totalSent < len)
     {
          ssize_t n = ::send(fd, data + totalSent, len - totalSent,
#ifdef MSG_NOSIGNAL
                             MSG_NOSIGNAL
#else
                             0
#endif
          );
          if (n < 0)
          {
               if (errno == EINTR)
                    continue;
               lastError = FormatErrno("send failed", errno);
               return false;
          }
          if (n == 0)
          {
               lastError = "Connection closed while sending";
               return false;
          }
          totalSent += static_cast<size_t>(n);
     }
     return true;
}

} // namespace

CDTCoreSocket::CDTCoreSocket()
     : m_bConnected(false),
       m_strHostIP("127.0.0.1"),
       m_iPort(0),
       m_bServer(false),
       m_nMaxPendingConnections(SOMAXCONN),
       m_strLastError(),
       m_nConnectionFd(-1),
       m_nListenFd(-1)
{
}

CDTCoreSocket::CDTCoreSocket(const char * hostIP, const int iPort, bool bServer)
     : m_bConnected(false),
       m_strHostIP(hostIP ? hostIP : "127.0.0.1"),
       m_iPort(iPort),
       m_bServer(bServer),
       m_nMaxPendingConnections(SOMAXCONN),
       m_strLastError(),
       m_nConnectionFd(-1),
       m_nListenFd(-1)
{
}

CDTCoreSocket::~CDTCoreSocket()
{
     Disconnect();
     if (m_nListenFd >= 0)
     {
          ::close(m_nListenFd);
          m_nListenFd = -1;
     }
}

bool CDTCoreSocket::SendString(CString str)
{
     if (!IsConnected())
     {
          m_strLastError = "Socket not connected";
          return false;
     }

     const char* raw = str.string();
     const size_t len = raw ? static_cast<size_t>(str.length()) : 0;
     std::string payload;
     payload.reserve(len + 1);
     if (len > 0)
          payload.append(raw, len);
     payload.push_back('\0');

     if (!SendAll(m_nConnectionFd, payload.data(), payload.size(), m_strLastError))
     {
          Disconnect();
          return false;
     }
     return true;
}

bool CDTCoreSocket::SendDataBlock(const char * lpData, const int iDataSize)
{
     if ((!lpData) || (iDataSize <= 0))
          return false;

     if (!IsConnected())
     {
          m_strLastError = "Socket not connected";
          return false;
     }

     if (!SendAll(m_nConnectionFd, lpData, static_cast<size_t>(iDataSize), m_strLastError))
     {
          Disconnect();
          return false;
     }
     return true;
}

bool CDTCoreSocket::ReceiveString(CString& strReceivedString)
{
     if (!IsConnected())
     {
          m_strLastError = "Socket not connected";
          return false;
     }

     std::string buffer;
     char ch = '\0';
     for (;;)
     {
          ssize_t n = ::recv(m_nConnectionFd, &ch, 1, 0);
          if (n < 0)
          {
               if (errno == EINTR)
                    continue;
               m_strLastError = FormatErrno("recv failed", errno);
               Disconnect();
               return false;
          }
          if (n == 0)
          {
               m_strLastError = "Connection closed by peer";
               Disconnect();
               return false;
          }
          if (ch == '\0')
          {
               break;
          }
          buffer.push_back(ch);
     }

     strReceivedString = buffer.c_str();
     return true;
}

int CDTCoreSocket::DataAvailable()
{
     if (!IsConnected())
          return -1;

     struct pollfd pfd;
     pfd.fd = m_nConnectionFd;
     pfd.events = POLLIN;
     pfd.revents = 0;

     int rc = ::poll(&pfd, 1, 0);
     if (rc < 0)
     {
          m_strLastError = FormatErrno("poll failed", errno);
          return 0;
     }
     return (rc > 0 && (pfd.revents & POLLIN)) ? 1 : 0;
}

bool CDTCoreSocket::ReceiveDataBlock(char * pData, const int iMax, int& BytesRead)
{
     BytesRead = 0;
     if (!pData || iMax <= 0)
          return false;

     if (!IsConnected())
     {
          m_strLastError = "Socket not connected";
          return false;
     }

     for (;;)
     {
          ssize_t n = ::recv(m_nConnectionFd, pData, static_cast<size_t>(iMax), 0);
          if (n < 0)
          {
               if (errno == EINTR)
                    continue;
               m_strLastError = FormatErrno("recv failed", errno);
               Disconnect();
               return false;
          }
          BytesRead = static_cast<int>(n);
          if (n == 0)
          {
               Disconnect();
          }
          return true;
     }
}

bool CDTCoreSocket::SetMaxPendingConnections(int iMaxConn)
{
     if (iMaxConn > 0)
          m_nMaxPendingConnections = iMaxConn;
     if (m_nListenFd < 0)
          return false;
     return true;
}

bool CDTCoreSocket::AcceptClientConnection(const int iPort, const int TimeOut)
{
     if (IsConnected())
     {
          m_strLastError = "Socket already connected";
          return false;
     }

     if (m_nListenFd < 0)
     {
          m_iPort = iPort;
          m_bServer = true;
          m_nListenFd = CreateServerSocket(iPort);
          if (m_nListenFd < 0)
               return false;
     }

     struct pollfd pfd;
     pfd.fd = m_nListenFd;
     pfd.events = POLLIN;
     pfd.revents = 0;

     int timeoutMs = (TimeOut < 0) ? -1 : TimeOut;
     int rc = 0;
     do
     {
          rc = ::poll(&pfd, 1, timeoutMs);
     } while (rc < 0 && errno == EINTR);

     if (rc <= 0)
     {
          if (rc < 0)
               m_strLastError = FormatErrno("poll failed on listen socket", errno);
          else
               m_strLastError = "Accept timed out";
          return false;
     }

     int clientFd = -1;
     do
     {
          clientFd = ::accept(m_nListenFd, nullptr, nullptr);
     } while (clientFd < 0 && errno == EINTR);

     if (clientFd < 0)
     {
          m_strLastError = FormatErrno("accept failed", errno);
          return false;
     }

     m_nConnectionFd = clientFd;
     m_bConnected = true;
     return true;
}

int CDTCoreSocket::ConnectToServer(const int iPort, const char * hostIP)
{
     Disconnect();

     m_bServer = false;
     if (hostIP && hostIP[0] != '\0')
     {
          m_strHostIP = hostIP;
     }
     else
     {
          m_strLastError = "Host not found []";
          return 0;
     }
     m_iPort = iPort;

     struct addrinfo hints;
     std::memset(&hints, 0, sizeof(hints));
     hints.ai_family = AF_UNSPEC;
     hints.ai_socktype = SOCK_STREAM;

     const std::string portStr = std::to_string(iPort);
     struct addrinfo* res = nullptr;
     int gaiErr = ::getaddrinfo(m_strHostIP.c_str(), portStr.c_str(), &hints, &res);
     if (gaiErr != 0 || !res)
     {
          m_strLastError = "Host not found [";
          m_strLastError += m_strHostIP;
          m_strLastError += "]: ";
          m_strLastError += ::gai_strerror(gaiErr);
          return 0;
     }

     int sockFd = -1;
     int lastErr = 0;
     for (struct addrinfo* p = res; p != nullptr; p = p->ai_next)
     {
          sockFd = ::socket(p->ai_family, p->ai_socktype, p->ai_protocol);
          if (sockFd < 0)
          {
               lastErr = errno;
               continue;
          }

          int rc = 0;
          do
          {
               rc = ::connect(sockFd, p->ai_addr, p->ai_addrlen);
          } while (rc < 0 && errno == EINTR);

          if (rc == 0)
          {
               break;
          }

          lastErr = errno;
          ::close(sockFd);
          sockFd = -1;
     }

     ::freeaddrinfo(res);

     if (sockFd < 0)
     {
          m_strLastError = FormatErrno("connect failed", lastErr ? lastErr : ECONNREFUSED);
          return 0;
     }

     m_nConnectionFd = sockFd;
     m_bConnected = true;
     return 1;
}

void CDTCoreSocket::Disconnect()
{
     if (m_nConnectionFd >= 0)
     {
          ::shutdown(m_nConnectionFd, SHUT_RDWR);
          ::close(m_nConnectionFd);
          m_nConnectionFd = -1;
     }
     m_bConnected = false;
}

bool CDTCoreSocket::Init(const char * hostIP, const int iPort, bool bServer)
{
     m_bServer = bServer;
     m_strHostIP = hostIP ? hostIP : "127.0.0.1";
     m_iPort = iPort;

     if (bServer)
     {
          if (m_nListenFd >= 0)
          {
               ::close(m_nListenFd);
               m_nListenFd = -1;
          }
          m_nListenFd = CreateServerSocket(m_iPort);
          return m_nListenFd >= 0;
     }

     return true;
}

int CDTCoreSocket::CreateServerSocket(int iPort)
{
     int fd = ::socket(AF_INET, SOCK_STREAM, 0);
     if (fd < 0)
     {
          m_strLastError = FormatErrno("socket failed", errno);
          return -1;
     }

     int opt = 1;
     (void)::setsockopt(fd, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof(opt));

     struct sockaddr_in addr;
     std::memset(&addr, 0, sizeof(addr));
     addr.sin_family = AF_INET;
     addr.sin_addr.s_addr = htonl(INADDR_ANY);
     addr.sin_port = htons(static_cast<uint16_t>(iPort));

     if (::bind(fd, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) < 0)
     {
          m_strLastError = FormatErrno("bind failed", errno);
          ::close(fd);
          return -1;
     }

     if (::listen(fd, m_nMaxPendingConnections) < 0)
     {
          m_strLastError = FormatErrno("listen failed", errno);
          ::close(fd);
          return -1;
     }

     return fd;
}

int CDTCoreSocket::IsConnected()
{
     if (m_nConnectionFd < 0 || !m_bConnected)
          return 0;

     struct pollfd pfd;
     pfd.fd = m_nConnectionFd;
     pfd.events = POLLIN;
     pfd.revents = 0;

     int rc = ::poll(&pfd, 1, 0);
     if (rc < 0)
     {
          if (errno == EINTR)
               return 1;
          Disconnect();
          return 0;
     }

     if (pfd.revents & (POLLERR | POLLNVAL))
     {
          Disconnect();
          return 0;
     }

     if (pfd.revents & (POLLIN | POLLHUP))
     {
          char peek = '\0';
          ssize_t n = ::recv(m_nConnectionFd, &peek, 1, MSG_PEEK | MSG_DONTWAIT);
          if (n == 0 || (n < 0 && errno != EAGAIN && errno != EWOULDBLOCK && errno != EINTR))
          {
               Disconnect();
               return 0;
          }
     }

     return 1;
}
