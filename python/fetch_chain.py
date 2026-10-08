"""Pull a real option chain from Yahoo Finance and cache it as CSV.

This script's ONLY job is to fetch and save real, messy market data -- wide
bid-ask spreads, stale quotes, zero-open-interest strikes, all of it. It
deliberately does NOT apply any liquidity filtering: that logic lives in the
C++ side (OptionChain::filter_liquid, in
include/volsurface/market/chain.hpp) so it's one implementation, tested once,
used everywhere -- rather than duplicating "what counts as a liquid quote"
in both Python and C++.

Why SPY: it's one of the most liquid option chains that exists, which means
the calibration work later (Heston fitting) is working against real
microstructure noise rather than a name so thinly traded the chain is mostly
empty strikes. Real chains, not synthetic inputs, is a non-negotiable per
the build spec.

Usage:
    python3 python/fetch_chain.py                  # SPY, default expiries
    python3 python/fetch_chain.py --ticker AAPL     # a different underlying
"""

import argparse
import csv
import sys
from datetime import date, datetime
from pathlib import Path

import yfinance as yf

# Target days-to-expiry we try to match against whatever expiries Yahoo
# actually lists (option expiries are fixed calendar dates, not arbitrary,
# so we pick whichever listed expiry is *closest* to each target). This
# spread -- roughly 1mo/2mo/3mo/6mo/1yr -- gives enough of a maturity ladder
# to see a term structure later, without pulling all ~29 listed expiries
# (each is a separate network request).
DEFAULT_TARGET_DAYS = [30, 60, 91, 182, 365]

CSV_COLUMNS = [
    "as_of", "expiry", "strike", "option_type", "bid", "ask", "last",
    "volume", "open_interest", "implied_vol_yahoo", "spot", "risk_free_rate",
]


def pick_expiries(all_expiries, target_days, as_of):
    """For each target day-count, pick the listed expiry closest to it.

    Real option chains only expire on specific dates Yahoo already lists --
    we can't ask for "the 91-day expiry" directly, so we find the nearest
    match instead. Returns a de-duplicated, sorted list of expiry strings.
    """
    picked = set()
    for target in target_days:
        best = min(
            all_expiries,
            key=lambda e: abs((datetime.strptime(e, "%Y-%m-%d").date() - as_of).days - target),
        )
        picked.add(best)
    return sorted(picked)


def fetch_risk_free_rate():
    """13-week Treasury bill yield (^IRX) as a risk-free rate proxy.

    Falls back to a fixed 4% if the lookup fails (e.g. no network) --
    calibration and pricing still need *some* value for r, and a stale-but-
    reasonable fallback is better than crashing the whole pull over one
    secondary data point.
    """
    try:
        history = yf.Ticker("^IRX").history(period="5d")
        last_close = history["Close"].iloc[-1]
        return float(last_close) / 100.0
    except Exception as exc:  # noqa: BLE001 -- deliberately broad: this is a best-effort fallback
        print(f"warning: could not fetch ^IRX ({exc}); falling back to r = 4.00%", file=sys.stderr)
        return 0.04


def fetch_chain(ticker_symbol: str, target_days):
    ticker = yf.Ticker(ticker_symbol)

    spot_history = ticker.history(period="1d")
    if spot_history.empty:
        raise RuntimeError(f"no price history returned for {ticker_symbol}")
    spot = float(spot_history["Close"].iloc[-1])

    risk_free_rate = fetch_risk_free_rate()
    as_of = date.today()

    all_expiries = ticker.options
    if not all_expiries:
        raise RuntimeError(f"{ticker_symbol} has no listed option expiries")
    expiries = pick_expiries(all_expiries, target_days, as_of)

    rows = []
    for expiry in expiries:
        chain = ticker.option_chain(expiry)
        for option_type, frame in (("call", chain.calls), ("put", chain.puts)):
            for _, row in frame.iterrows():
                rows.append({
                    "as_of": as_of.isoformat(),
                    "expiry": expiry,
                    "strike": row["strike"],
                    "option_type": option_type,
                    "bid": row["bid"],
                    "ask": row["ask"],
                    "last": row["lastPrice"],
                    "volume": 0 if row["volume"] != row["volume"] else row["volume"],  # NaN check
                    "open_interest": 0 if row["openInterest"] != row["openInterest"] else row["openInterest"],
                    "implied_vol_yahoo": row["impliedVolatility"],
                    "spot": spot,
                    "risk_free_rate": risk_free_rate,
                })
        print(f"  {expiry}: {len(chain.calls)} calls, {len(chain.puts)} puts")

    return rows, spot, risk_free_rate, as_of


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ticker", default="SPY", help="underlying ticker symbol (default: SPY)")
    parser.add_argument("--target-days", type=int, nargs="+", default=DEFAULT_TARGET_DAYS,
                         help="target days-to-expiry to sample (default: 30 60 91 182 365)")
    args = parser.parse_args()

    print(f"Fetching option chain for {args.ticker}...")
    rows, spot, risk_free_rate, as_of = fetch_chain(args.ticker, args.target_days)

    out_dir = Path(__file__).resolve().parent.parent / "data" / "chains"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{args.ticker}_{as_of.isoformat()}.csv"

    with out_path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=CSV_COLUMNS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSpot: {spot:.2f}   Risk-free rate: {risk_free_rate:.4%}")
    print(f"Wrote {len(rows)} raw (unfiltered) quotes to {out_path}")


if __name__ == "__main__":
    main()
