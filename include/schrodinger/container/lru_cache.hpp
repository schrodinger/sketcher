#include <boost/noncopyable.hpp>
#include <iterator>
#include <list>
#include <memory>
#include <unordered_map>

namespace schrodinger
{
namespace container
{
/*
 * An implementation of an LRU cache for internal use.
 */
template <class KeyType, class ValueType> class lru_cache
    : public boost::noncopyable
{
  public:
    explicit lru_cache(const unsigned int capacity) : m_capacity(capacity){};

    /*
     * We're returning a pointer to a copy of the cached value so we can more
     * easily handle absent keys.
     */
    std::shared_ptr<ValueType> get(const KeyType& key)
    {
        auto entry = m_data.find(key);
        if (entry == m_data.end()) {
            return nullptr;
        }

        m_keys.splice(m_keys.end(), m_keys, entry->second.second);

        // creating copy of the cached value
        const auto& return_value = entry->second.first;
        return std::make_shared<ValueType>(return_value);
    }

    void put(const KeyType& key, ValueType value)
    {
        if (m_capacity == 0) {
            return;
        }

        auto entry = m_data.find(key);
        if (entry != m_data.end()) {
            entry->second.first = std::move(value);
            m_keys.splice(m_keys.end(), m_keys, entry->second.second);
            return;
        }

        // do removal before addition so we can add new entries
        if (is_full()) {
            remove_lru_entry();
        }

        m_keys.push_back(key);
        try {
            m_data.emplace(
                key, std::make_pair(std::move(value), std::prev(m_keys.end())));
        } catch (...) {
            m_keys.pop_back();
            throw;
        }
    }

    size_t size() const
    {
        return m_data.size();
    }

  private:
    bool is_full()
    {
        return m_data.size() >= m_capacity;
    }

    /*
     * Utility function to remove least recently used entry.
     */
    void remove_lru_entry()
    {
        m_data.erase(m_keys.front());
        m_keys.pop_front();
    }

    using key_list_t = std::list<KeyType>;
    using cache_entry_t = std::pair<ValueType, typename key_list_t::iterator>;
    std::unordered_map<KeyType, cache_entry_t> m_data{};
    key_list_t m_keys{};

    unsigned int m_capacity = 0;
};
} // namespace container
} // namespace schrodinger
