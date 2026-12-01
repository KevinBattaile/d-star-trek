#include "DTCoreSocket.h"

#include <arpa/inet.h>
#include <atomic>
#include <cstring>
#include <iostream>
#include <netinet/in.h>
#include <string>
#include <sys/socket.h>
#include <thread>
#include <unistd.h>

namespace {

bool ReadNullTerminated(int fd, std::string& out)
{
    out.clear();
    char ch = '\0';
    for (;;)
    {
        ssize_t n = ::recv(fd, &ch, 1, 0);
        if (n <= 0)
            return false;
        if (ch == '\0')
            return true;
        out.push_back(ch);
    }
}

bool WriteNullTerminated(int fd, const std::string& msg)
{
    std::string payload = msg;
    payload.push_back('\0');
    size_t sent = 0;
    while (sent < payload.size())
    {
        ssize_t n = ::send(fd, payload.data() + sent, payload.size() - sent, 0);
        if (n <= 0)
            return false;
        sent += static_cast<size_t>(n);
    }
    return true;
}

} // namespace

int main()
{
    // 1. Bind an ephemeral TCP port on 127.0.0.1
    int listenFd = ::socket(AF_INET, SOCK_STREAM, 0);
    if (listenFd < 0)
    {
        std::cerr << "FAIL: could not create listen socket\n";
        return 1;
    }

    int opt = 1;
    ::setsockopt(listenFd, SOL_SOCKET, SO_REUSEADDR, &opt, sizeof(opt));

    struct sockaddr_in addr;
    std::memset(&addr, 0, sizeof(addr));
    addr.sin_family = AF_INET;
    addr.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    addr.sin_port = 0; // ephemeral

    if (::bind(listenFd, reinterpret_cast<struct sockaddr*>(&addr), sizeof(addr)) < 0 ||
        ::listen(listenFd, 1) < 0)
    {
        std::cerr << "FAIL: bind/listen failed\n";
        ::close(listenFd);
        return 1;
    }

    socklen_t addrLen = sizeof(addr);
    if (::getsockname(listenFd, reinterpret_cast<struct sockaddr*>(&addr), &addrLen) < 0)
    {
        std::cerr << "FAIL: getsockname failed\n";
        ::close(listenFd);
        return 1;
    }
    const int port = ntohs(addr.sin_port);

    const std::string kClientMsg = "dtUpdateDisplay Image = {test_001.img} ReflnFile = {test.ref} Module = dtintegrate";
    const std::string kServerReply = "ACK_OK";

    std::atomic<bool> serverOk{false};
    std::string serverReceived;

    std::thread serverThread([&]() {
        int clientFd = ::accept(listenFd, nullptr, nullptr);
        if (clientFd >= 0)
        {
            if (ReadNullTerminated(clientFd, serverReceived) &&
                WriteNullTerminated(clientFd, kServerReply))
            {
                serverOk.store(true);
            }
            ::close(clientFd);
        }
        ::close(listenFd);
    });

    // 2. Test CDTCoreSocket client connect, send, receive, and IsConnected
    CDTCoreSocket sock;
    if (sock.IsConnected())
    {
        std::cerr << "FAIL: new socket should not report connected\n";
        serverThread.join();
        return 1;
    }

    if (!sock.ConnectToServer(port, "127.0.0.1"))
    {
        std::cerr << "FAIL: ConnectToServer failed: " << sock.GetLastError() << "\n";
        serverThread.join();
        return 1;
    }

    if (!sock.IsConnected())
    {
        std::cerr << "FAIL: IsConnected should be true after connect\n";
        serverThread.join();
        return 1;
    }

    if (!sock.SendString(CString(kClientMsg.c_str())))
    {
        std::cerr << "FAIL: SendString failed: " << sock.GetLastError() << "\n";
        serverThread.join();
        return 1;
    }

    CString reply;
    if (!sock.ReceiveString(reply))
    {
        std::cerr << "FAIL: ReceiveString failed: " << sock.GetLastError() << "\n";
        serverThread.join();
        return 1;
    }

    serverThread.join();

    if (!serverOk.load() || serverReceived != kClientMsg)
    {
        std::cerr << "FAIL: server received '" << serverReceived
                  << "', expected '" << kClientMsg << "'\n";
        return 1;
    }

    if (std::string(reply.string()) != kServerReply)
    {
        std::cerr << "FAIL: client received '" << reply.string()
                  << "', expected '" << kServerReply << "'\n";
        return 1;
    }

    // 3. Verify graceful failure on connection to closed port
    CDTCoreSocket failSock;
    if (failSock.ConnectToServer(port, "127.0.0.1"))
    {
        std::cerr << "FAIL: expected ConnectToServer on closed port to fail\n";
        return 1;
    }
    if (std::strlen(failSock.GetLastError()) == 0)
    {
        std::cerr << "FAIL: GetLastError should be populated on failed connect\n";
        return 1;
    }

    std::cout << "PASS: CDTCoreSocket loopback send/receive and error handling verified.\n";
    return 0;
}
