#define BOOST_TEST_MODULE test_lru_cache

#include <memory>
#include <string>

#include <boost/test/unit_test.hpp>

#include "schrodinger/rdkit_extensions/lru_cache.h"

using schrodinger::rdkit_extensions::LruCache;

BOOST_AUTO_TEST_CASE(test_absent_entries_return_nullptr)
{
    LruCache<int, int> cache(1);
    BOOST_TEST(cache.get(1) == nullptr);

    cache.put(1, 2);
    BOOST_TEST(cache.get(2) == nullptr);
}

BOOST_AUTO_TEST_CASE(test_can_add_entries)
{
    LruCache<int, int> cache(1);

    cache.put(1, 2);
    BOOST_TEST(*cache.get(1) == 2);

    cache.put(2, 3);
    BOOST_TEST(*cache.get(2) == 3);
}

BOOST_AUTO_TEST_CASE(test_maintains_size)
{
    LruCache<int, int> cache(1);

    cache.put(1, 2);
    BOOST_TEST(cache.size() == 1);

    cache.put(2, 3);
    BOOST_TEST(cache.size() == 1);
}

BOOST_AUTO_TEST_CASE(test_keeps_most_recent_entries)
{
    LruCache<int, int> cache(2);

    cache.put(1, 2);
    cache.put(2, 4);
    cache.put(3, 6);
    BOOST_TEST(cache.get(1) == nullptr);
    BOOST_TEST(*cache.get(2) == 4);
    BOOST_TEST(*cache.get(3) == 6);

    // looking up an entry should make it the most recently used
    static_cast<void>(cache.get(2));
    cache.put(4, 8);
    BOOST_TEST(cache.get(3) == nullptr);
    BOOST_TEST(*cache.get(2) == 4);
    BOOST_TEST(*cache.get(4) == 8);
}

BOOST_AUTO_TEST_CASE(test_replacing_entry_marks_it_most_recently_used)
{
    LruCache<int, int> cache(2);

    cache.put(1, 2);
    cache.put(2, 4);
    cache.put(1, 3);
    BOOST_TEST(cache.size() == 2);
    BOOST_TEST(*cache.get(1) == 3);

    // entry 2 is now the least recently used, so it should be evicted
    cache.put(3, 6);
    BOOST_TEST(cache.get(2) == nullptr);
    BOOST_TEST(*cache.get(1) == 3);
    BOOST_TEST(*cache.get(3) == 6);
}

BOOST_AUTO_TEST_CASE(test_get_does_not_copy_values)
{
    LruCache<std::string, std::string> cache(2);
    cache.put("key", "value");

    const auto* first = cache.get("key");
    const auto* second = cache.get("key");
    BOOST_TEST(first == second);
    BOOST_TEST(*first == "value");
}

BOOST_AUTO_TEST_CASE(test_move_only_values)
{
    LruCache<int, std::unique_ptr<int>> cache(1);
    cache.put(1, std::make_unique<int>(2));
    BOOST_TEST(**cache.get(1) == 2);
}

BOOST_AUTO_TEST_CASE(test_clear)
{
    LruCache<int, int> cache(2);
    cache.put(1, 2);
    cache.put(2, 4);

    cache.clear();
    BOOST_TEST(cache.size() == 0);
    BOOST_TEST(cache.get(1) == nullptr);
    BOOST_TEST(cache.get(2) == nullptr);

    // the cache should still be usable at full capacity after clearing
    cache.put(3, 6);
    cache.put(4, 8);
    BOOST_TEST(cache.size() == 2);
    BOOST_TEST(*cache.get(3) == 6);
    BOOST_TEST(*cache.get(4) == 8);
}

BOOST_AUTO_TEST_CASE(test_zero_capacity_stores_nothing)
{
    LruCache<int, int> cache(0);
    cache.put(1, 2);
    BOOST_TEST(cache.size() == 0);
    BOOST_TEST(cache.get(1) == nullptr);
}
