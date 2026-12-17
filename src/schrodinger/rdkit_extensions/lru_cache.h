#pragma once

#include <cstddef>
#include <iterator>
#include <list>
#include <unordered_map>
#include <utility>

namespace schrodinger::rdkit_extensions
{

/**
 * A cache that holds a limited number of entries. Once the cache is full,
 * adding a new entry evicts the least recently used one. Both get() and put()
 * count as a use of an entry.
 *
 * Lookups, insertions, and evictions take constant time on average. This class
 * isn't thread-safe, and get() modifies the cache, so concurrent calls to
 * get() also require external synchronization.
 */
template <class KeyType, class ValueType> class LruCache
{
  public:
    /**
     * @param capacity The maximum number of entries. A cache with a capacity
     * of zero never stores anything.
     */
    explicit LruCache(const std::size_t capacity) : m_capacity(capacity)
    {
    }

    LruCache(const LruCache&) = delete;
    LruCache& operator=(const LruCache&) = delete;

    /**
     * Look up a cached value and mark it as the most recently used entry.
     * @return A pointer to the cached value, or nullptr if key isn't cached.
     * The pointer remains valid until the next call to put() or clear().
     */
    const ValueType* get(const KeyType& key)
    {
        auto entry = m_entries.find(key);
        if (entry == m_entries.end()) {
            return nullptr;
        }
        markMostRecentlyUsed(entry->second);
        return &entry->second.value;
    }

    /**
     * Add or replace the cached value for key and mark it as the most recently
     * used entry. If this adds an entry to a full cache, the least recently
     * used entry is evicted first.
     */
    void put(const KeyType& key, ValueType value)
    {
        if (m_capacity == 0) {
            return;
        }

        if (auto entry = m_entries.find(key); entry != m_entries.end()) {
            entry->second.value = std::move(value);
            markMostRecentlyUsed(entry->second);
            return;
        }

        if (m_entries.size() >= m_capacity) {
            evictLeastRecentlyUsed();
        }

        m_usage_order.push_back(key);
        try {
            m_entries.emplace(
                key, Entry{std::move(value), std::prev(m_usage_order.end())});
        } catch (...) {
            m_usage_order.pop_back();
            throw;
        }
    }

    /**
     * Remove all entries.
     */
    void clear()
    {
        m_entries.clear();
        m_usage_order.clear();
    }

    /**
     * @return The number of cached entries.
     */
    std::size_t size() const
    {
        return m_entries.size();
    }

  private:
    // Keys ordered from least to most recently used
    using UsageOrder = std::list<KeyType>;

    struct Entry {
        ValueType value;
        typename UsageOrder::iterator usage_position;
    };

    void markMostRecentlyUsed(Entry& entry)
    {
        m_usage_order.splice(m_usage_order.end(), m_usage_order,
                             entry.usage_position);
    }

    void evictLeastRecentlyUsed()
    {
        m_entries.erase(m_usage_order.front());
        m_usage_order.pop_front();
    }

    std::unordered_map<KeyType, Entry> m_entries;
    UsageOrder m_usage_order;
    std::size_t m_capacity;
};

} // namespace schrodinger::rdkit_extensions
