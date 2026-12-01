#include "EigerJson.h"

#include <cctype>
#include <cstdlib>
#include <cstring>

namespace dtrek {
namespace eiger {

namespace {

class JsonParser
{
public:
    JsonParser(const char* data, size_t len)
        : m_pData(data), m_nLen(len), m_nPos(0) {}

    bool parse(CEigerJsonValue& out, std::string* err)
    {
        skipWS();
        if (!parseValue(out, 0))
        {
            if (err)
                *err = m_sErr.empty() ? "JSON parse error" : m_sErr;
            return false;
        }
        skipWS();
        if (m_nPos != m_nLen)
        {
            if (err)
                *err = "Trailing characters after JSON value";
            return false;
        }
        return true;
    }

private:
    const char* m_pData;
    size_t m_nLen;
    size_t m_nPos;
    std::string m_sErr;

    static constexpr int kMaxDepth = 64;

    void skipWS()
    {
        while (m_nPos < m_nLen &&
               (m_pData[m_nPos] == ' ' || m_pData[m_nPos] == '\t' ||
                m_pData[m_nPos] == '\r' || m_pData[m_nPos] == '\n'))
        {
            ++m_nPos;
        }
    }

    bool parseValue(CEigerJsonValue& out, int depth)
    {
        if (depth > kMaxDepth)
        {
            m_sErr = "JSON nesting too deep";
            return false;
        }
        skipWS();
        if (m_nPos >= m_nLen)
        {
            m_sErr = "Unexpected end of JSON input";
            return false;
        }

        char c = m_pData[m_nPos];
        if (c == '{')
            return parseObject(out, depth + 1);
        if (c == '[')
            return parseArray(out, depth + 1);
        if (c == '"')
        {
            std::string s;
            if (!parseString(s))
                return false;
            out = CEigerJsonValue(std::move(s));
            return true;
        }
        if (c == 't')
            return parseLiteral("true", CEigerJsonValue(true), out);
        if (c == 'f')
            return parseLiteral("false", CEigerJsonValue(false), out);
        if (c == 'n')
            return parseLiteral("null", CEigerJsonValue(), out);
        if (c == '-' || (c >= '0' && c <= '9'))
            return parseNumber(out);

        m_sErr = std::string("Unexpected character in JSON: ") + c;
        return false;
    }

    bool parseLiteral(const char* lit, CEigerJsonValue val, CEigerJsonValue& out)
    {
        size_t len = std::strlen(lit);
        if (m_nPos + len > m_nLen || std::memcmp(m_pData + m_nPos, lit, len) != 0)
        {
            m_sErr = std::string("Invalid JSON literal, expected ") + lit;
            return false;
        }
        m_nPos += len;
        out = std::move(val);
        return true;
    }

    bool parseNumber(CEigerJsonValue& out)
    {
        size_t start = m_nPos;
        if (m_pData[m_nPos] == '-')
            ++m_nPos;
        if (m_nPos >= m_nLen || !std::isdigit(static_cast<unsigned char>(m_pData[m_nPos])))
        {
            m_sErr = "Invalid JSON number";
            return false;
        }
        while (m_nPos < m_nLen && std::isdigit(static_cast<unsigned char>(m_pData[m_nPos])))
            ++m_nPos;
        if (m_nPos < m_nLen && m_pData[m_nPos] == '.')
        {
            ++m_nPos;
            while (m_nPos < m_nLen && std::isdigit(static_cast<unsigned char>(m_pData[m_nPos])))
                ++m_nPos;
        }
        if (m_nPos < m_nLen && (m_pData[m_nPos] == 'e' || m_pData[m_nPos] == 'E'))
        {
            ++m_nPos;
            if (m_nPos < m_nLen && (m_pData[m_nPos] == '+' || m_pData[m_nPos] == '-'))
                ++m_nPos;
            while (m_nPos < m_nLen && std::isdigit(static_cast<unsigned char>(m_pData[m_nPos])))
                ++m_nPos;
        }
        std::string numStr(m_pData + start, m_nPos - start);
        char* endPtr = nullptr;
        double d = std::strtod(numStr.c_str(), &endPtr);
        if (endPtr != numStr.c_str() + numStr.size())
        {
            m_sErr = "Failed to parse JSON number: " + numStr;
            return false;
        }
        out = CEigerJsonValue(d);
        return true;
    }

    bool parseString(std::string& out)
    {
        if (m_nPos >= m_nLen || m_pData[m_nPos] != '"')
            return false;
        ++m_nPos;
        out.clear();
        while (m_nPos < m_nLen)
        {
            char c = m_pData[m_nPos++];
            if (c == '"')
                return true;
            if (c == '\\')
            {
                if (m_nPos >= m_nLen)
                {
                    m_sErr = "Unterminated escape in JSON string";
                    return false;
                }
                char esc = m_pData[m_nPos++];
                switch (esc)
                {
                case '"':  out.push_back('"'); break;
                case '\\': out.push_back('\\'); break;
                case '/':  out.push_back('/'); break;
                case 'b':  out.push_back('\b'); break;
                case 'f':  out.push_back('\f'); break;
                case 'n':  out.push_back('\n'); break;
                case 'r':  out.push_back('\r'); break;
                case 't':  out.push_back('\t'); break;
                case 'u':
                    if (m_nPos + 4 > m_nLen)
                    {
                        m_sErr = "Invalid \\u escape";
                        return false;
                    }
                    {
                        std::string hex(m_pData + m_nPos, 4);
                        unsigned long cp = std::strtoul(hex.c_str(), nullptr, 16);
                        m_nPos += 4;
                        if (cp < 0x80)
                            out.push_back(static_cast<char>(cp));
                        else
                            out.push_back('?');
                    }
                    break;
                default:
                    out.push_back(esc);
                    break;
                }
            }
            else
            {
                out.push_back(c);
            }
        }
        m_sErr = "Unterminated JSON string";
        return false;
    }

    bool parseArray(CEigerJsonValue& out, int depth)
    {
        ++m_nPos; // '['
        std::vector<CEigerJsonValue> arr;
        skipWS();
        if (m_nPos < m_nLen && m_pData[m_nPos] == ']')
        {
            ++m_nPos;
            out = CEigerJsonValue(std::move(arr));
            return true;
        }
        for (;;)
        {
            CEigerJsonValue elem;
            if (!parseValue(elem, depth))
                return false;
            arr.push_back(std::move(elem));
            skipWS();
            if (m_nPos >= m_nLen)
            {
                m_sErr = "Unterminated JSON array";
                return false;
            }
            if (m_pData[m_nPos] == ']')
            {
                ++m_nPos;
                out = CEigerJsonValue(std::move(arr));
                return true;
            }
            if (m_pData[m_nPos] != ',')
            {
                m_sErr = "Expected ',' or ']' in JSON array";
                return false;
            }
            ++m_nPos;
        }
    }

    bool parseObject(CEigerJsonValue& out, int depth)
    {
        ++m_nPos; // '{'
        std::map<std::string, CEigerJsonValue> obj;
        skipWS();
        if (m_nPos < m_nLen && m_pData[m_nPos] == '}')
        {
            ++m_nPos;
            out = CEigerJsonValue(std::move(obj));
            return true;
        }
        for (;;)
        {
            skipWS();
            std::string key;
            if (!parseString(key))
            {
                m_sErr = "Expected string key in JSON object";
                return false;
            }
            skipWS();
            if (m_nPos >= m_nLen || m_pData[m_nPos] != ':')
            {
                m_sErr = "Expected ':' after JSON object key";
                return false;
            }
            ++m_nPos;
            CEigerJsonValue val;
            if (!parseValue(val, depth))
                return false;
            obj[std::move(key)] = std::move(val);
            skipWS();
            if (m_nPos >= m_nLen)
            {
                m_sErr = "Unterminated JSON object";
                return false;
            }
            if (m_pData[m_nPos] == '}')
            {
                ++m_nPos;
                out = CEigerJsonValue(std::move(obj));
                return true;
            }
            if (m_pData[m_nPos] != ',')
            {
                m_sErr = "Expected ',' or '}' in JSON object";
                return false;
            }
            ++m_nPos;
        }
    }
};

} // namespace

bool bParseJson(const char* pData, size_t nLen,
                CEigerJsonValue& oOut, std::string* psError)
{
    if (!pData)
    {
        if (psError)
            *psError = "Null JSON buffer";
        return false;
    }
    JsonParser parser(pData, nLen);
    return parser.parse(oOut, psError);
}

} // namespace eiger
} // namespace dtrek
