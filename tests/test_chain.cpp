#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <optional>
#include <string>

#include "volsurface/market/chain.hpp"

using namespace volsurface;
using namespace volsurface::market;

namespace {

// VOLSURFACE_SOURCE_DIR is injected by CMakeLists.txt so this test can find
// data/chains/ regardless of where the build directory lives.
std::filesystem::path chains_dir() {
    return std::filesystem::path(VOLSURFACE_SOURCE_DIR) / "data" / "chains";
}

// Picks the most recently fetched chain CSV rather than a hardcoded
// filename -- python/fetch_chain.py names files by today's date, so a
// hardcoded name would break the moment the cache is refreshed. There's
// nothing else to distinguish "the" file to test against besides recency.
std::optional<std::filesystem::path> most_recent_chain_csv() {
    if (!std::filesystem::exists(chains_dir())) return std::nullopt;

    std::optional<std::filesystem::path> newest;
    std::filesystem::file_time_type newest_time;
    for (const auto& entry : std::filesystem::directory_iterator(chains_dir())) {
        if (entry.path().extension() != ".csv") continue;
        const auto mtime = entry.last_write_time();
        if (!newest || mtime > newest_time) {
            newest = entry.path();
            newest_time = mtime;
        }
    }
    return newest;
}

} // namespace

TEST_CASE("OptionChain loads a real cached Yahoo Finance chain", "[chain]") {
    const auto path = most_recent_chain_csv();
    if (!path) {
        SKIP("no cached chain found in data/chains/ -- run `python3 python/fetch_chain.py` first");
    }

    const OptionChain chain = OptionChain::load_csv(path->string());

    CHECK(chain.size() > 0);
    CHECK(chain.spot().value() > 0.0);
    CHECK(chain.risk_free_rate().value() > 0.0);
    CHECK(chain.risk_free_rate().value() < 0.20); // sanity bound, not a real market constraint

    // Every quote should have a strictly positive time to expiry, since
    // fetch_chain.py only ever pulls expiries in the future.
    for (const auto& q : chain.quotes()) {
        CHECK(chain.time_to_expiry(q).value() > 0.0);
    }
}

TEST_CASE("filter_liquid keeps only two-sided, liquid, tight-spread quotes", "[chain]") {
    const auto path = most_recent_chain_csv();
    if (!path) {
        SKIP("no cached chain found in data/chains/ -- run `python3 python/fetch_chain.py` first");
    }

    const OptionChain chain = OptionChain::load_csv(path->string());
    const OptionChain filtered = chain.filter_liquid(/*min_open_interest=*/10.0, /*max_relative_spread=*/0.5);

    // A real chain always has at least some illiquid strikes far from the
    // money -- if filtering didn't actually remove anything, the filter
    // logic (or the test data) is broken.
    CHECK(filtered.size() < chain.size());
    CHECK(filtered.size() > 0);

    for (const auto& q : filtered.quotes()) {
        CHECK(q.bid > 0.0);
        CHECK(q.ask > q.bid);
        CHECK(q.open_interest >= 10.0);
        CHECK(q.relative_spread() <= 0.5);
    }
}
