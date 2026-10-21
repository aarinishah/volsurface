#pragma once

#include "volsurface/core/daycount.hpp"
#include "volsurface/core/types.hpp"

namespace volsurface::market {

// A single option quote from a real chain (one row of a cached CSV written
// by python/fetch_chain.py). Deliberately a plain data struct -- filtering
// and grouping logic lives in OptionChain, not here.
struct Quote {
    Date expiry;
    Strike strike;
    OptionType type;
    double bid;
    double ask;
    double last;
    double volume;
    double open_interest;
    double implied_vol_reference; // the data source's own IV calc -- a sanity check, not authoritative

    double mid() const noexcept { return 0.5 * (bid + ask); }
    double relative_spread() const noexcept { return (ask - bid) / mid(); }
};

} // namespace volsurface::market
