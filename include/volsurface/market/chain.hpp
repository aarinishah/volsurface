#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "volsurface/core/daycount.hpp"
#include "volsurface/core/types.hpp"
#include "volsurface/market/quote.hpp"

namespace volsurface::market {

// A snapshot of an option chain for one underlying at one point in time,
// loaded from a CSV written by python/fetch_chain.py. Fetching real market
// data is Python's job (yfinance); deciding what counts as a *liquid* quote
// is this class's job -- one implementation, tested once, rather than
// duplicating that logic on both sides of the language boundary.
class OptionChain {
public:
    // Parses the CSV schema written by python/fetch_chain.py:
    //   as_of,expiry,strike,option_type,bid,ask,last,volume,open_interest,
    //   implied_vol_yahoo,spot,risk_free_rate
    // Throws std::runtime_error if the file can't be opened or the header
    // doesn't match that exact schema (a loud failure here is better than
    // silently misreading a column if the two sides ever drift out of sync).
    static OptionChain load_csv(const std::string& path);

    const std::vector<Quote>& quotes() const noexcept { return quotes_; }
    Spot spot() const noexcept { return spot_; }
    Rate risk_free_rate() const noexcept { return risk_free_rate_; }
    Date as_of() const noexcept { return as_of_; }
    std::size_t size() const noexcept { return quotes_.size(); }

    // Time to expiry (ACT/365F) for a quote in this chain, as of as_of().
    Time time_to_expiry(const Quote& q) const;

    // Returns a new chain containing only quotes that look like a real,
    // tradeable two-sided market: positive open interest, a valid bid < ask,
    // and a bid-ask spread that isn't a large fraction of the mid price
    // (wide relative spreads are the signature of a stale or illiquid
    // quote, not a "cheap" one). Defaults follow §4 of the build spec.
    OptionChain filter_liquid(double min_open_interest = 10.0,
                               double max_relative_spread = 0.5) const;

private:
    std::vector<Quote> quotes_;
    Spot spot_{};
    Rate risk_free_rate_{};
    Date as_of_{};
};

} // namespace volsurface::market
