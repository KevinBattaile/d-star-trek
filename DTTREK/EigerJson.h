#ifndef DT_EIGER_JSON_H
#define DT_EIGER_JSON_H

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace dtrek {
namespace eiger {

class CEigerJsonValue
{
public:
    enum class Type
    {
        Null,
        Bool,
        Number,
        String,
        Array,
        Object
    };

    CEigerJsonValue() : m_eType(Type::Null) {}
    explicit CEigerJsonValue(bool b) : m_eType(Type::Bool), m_bVal(b) {}
    explicit CEigerJsonValue(double d) : m_eType(Type::Number), m_dVal(d) {}
    explicit CEigerJsonValue(std::string s) : m_eType(Type::String), m_sVal(std::move(s)) {}
    explicit CEigerJsonValue(std::vector<CEigerJsonValue> a)
        : m_eType(Type::Array), m_vecVal(std::move(a)) {}
    explicit CEigerJsonValue(std::map<std::string, CEigerJsonValue> o)
        : m_eType(Type::Object), m_mapVal(std::move(o)) {}

    Type eType() const { return m_eType; }
    bool bIsNull() const { return m_eType == Type::Null; }
    bool bIsBool() const { return m_eType == Type::Bool; }
    bool bIsNumber() const { return m_eType == Type::Number; }
    bool bIsString() const { return m_eType == Type::String; }
    bool bIsArray() const { return m_eType == Type::Array; }
    bool bIsObject() const { return m_eType == Type::Object; }

    bool bAsBool(bool def = false) const { return bIsBool() ? m_bVal : def; }
    double dAsDouble(double def = 0.0) const { return bIsNumber() ? m_dVal : def; }
    int64_t nAsInt64(int64_t def = 0) const
    {
        return bIsNumber() ? static_cast<int64_t>(m_dVal) : def;
    }
    const std::string& sAsString() const { return m_sVal; }
    const std::vector<CEigerJsonValue>& vecAsArray() const { return m_vecVal; }
    const std::map<std::string, CEigerJsonValue>& mapAsObject() const { return m_mapVal; }

    const CEigerJsonValue* pGet(const std::string& key) const
    {
        if (!bIsObject())
            return nullptr;
        auto it = m_mapVal.find(key);
        return (it != m_mapVal.end()) ? &it->second : nullptr;
    }

    bool bGetString(const std::string& key, std::string& out) const
    {
        const auto* v = pGet(key);
        if (v && v->bIsString())
        {
            out = v->sAsString();
            return true;
        }
        return false;
    }

    bool bGetDouble(const std::string& key, double& out) const
    {
        const auto* v = pGet(key);
        if (v && v->bIsNumber())
        {
            out = v->dAsDouble();
            return true;
        }
        return false;
    }

    bool bGetInt64(const std::string& key, int64_t& out) const
    {
        const auto* v = pGet(key);
        if (v && v->bIsNumber())
        {
            out = v->nAsInt64();
            return true;
        }
        return false;
    }

    bool bGetBool(const std::string& key, bool& out) const
    {
        const auto* v = pGet(key);
        if (v && v->bIsBool())
        {
            out = v->bAsBool();
            return true;
        }
        return false;
    }

private:
    Type m_eType;
    bool m_bVal = false;
    double m_dVal = 0.0;
    std::string m_sVal;
    std::vector<CEigerJsonValue> m_vecVal;
    std::map<std::string, CEigerJsonValue> m_mapVal;
};

// Parse JSON text into CEigerJsonValue. Returns true on success.
bool bParseJson(const char* pData, size_t nLen,
                CEigerJsonValue& oOut, std::string* psError = nullptr);

inline bool bParseJson(const std::string& sJson,
                       CEigerJsonValue& oOut, std::string* psError = nullptr)
{
    return bParseJson(sJson.data(), sJson.size(), oOut, psError);
}

} // namespace eiger
} // namespace dtrek

#endif // DT_EIGER_JSON_H
