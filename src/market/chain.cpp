#include "volsurface/market/chain.hpp"

#include <chrono>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace volsurface::market {

namespace {

// The exact header row python/fetch_chain.py writes. Checked on load so a
// schema drift between the two sides fails loudly instead of silently
// misreading a column.
constexpr const char* kExpectedHeader =
    "as_of,expiry,strike,option_type,bid,ask,last,volume,open_interest,"
    "implied_vol_yahoo,spot,risk_free_rate";

// Python's csv module writes "\r\n" line endings regardless of platform.
// std::getline here only splits on '\n', so every line -- including the
// header -- otherwise arrives with a trailing '\r' still attached, which
// would silently corrupt the last field of each row.
std::string strip_trailing_cr(std::string line) {
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }
    return line;
}

std::vector<std::string> split_csv_line(const std::string& line) {
    std::vector<std::string> fields;
    std::stringstream ss(line);
    std::string field;
    while (std::getline(ss, field, ',')) {
        fields.push_back(field);
    }
    return fields;
}

// Parses "YYYY-MM-DD" directly rather than via std::chrono::parse, which
// keeps this independent of standard-library locale/format support that
// varies across compiler versions.
Date parse_date(const std::string& s) {
    int year, month, day;
    char dash1, dash2;
    std::istringstream iss(s);
    iss >> year >> dash1 >> month >> dash2 >> day;
    return std::chrono::sys_days{std::chrono::year{year} / std::chrono::month{static_cast<unsigned>(month)} /
                                  std::chrono::day{static_cast<unsigned>(day)}};
}

} // namespace

OptionChain OptionChain::load_csv(const std::string& path) {
    std::ifstream file(path);
    if (!file.is_open()) {
        throw std::runtime_error("OptionChain::load_csv: could not open " + path);
    }

    std::string header_line;
    std::getline(file, header_line);
    header_line = strip_trailing_cr(header_line);
    if (header_line != kExpectedHeader) {
        throw std::runtime_error(
            "OptionChain::load_csv: unexpected CSV header in " + path +
            " -- expected schema \"" + kExpectedHeader + "\", got \"" + header_line + "\"");
    }

    OptionChain chain;
    bool have_chain_level_fields = false;
    std::string line;

    while (std::getline(file, line)) {
        line = strip_trailing_cr(line);
        if (line.empty()) continue;
        const auto f = split_csv_line(line);
        // as_of, expiry, strike, option_type, bid, ask, last, volume,
        // open_interest, implied_vol_yahoo, spot, risk_free_rate
        if (f.size() != 12) {
            throw std::runtime_error("OptionChain::load_csv: malformed row (expected 12 fields): " + line);
        }

        if (!have_chain_level_fields) {
            chain.as_of_ = parse_date(f[0]);
            chain.spot_ = Spot{std::stod(f[10])};
            chain.risk_free_rate_ = Rate{std::stod(f[11])};
            have_chain_level_fields = true;
        }

        Quote q;
        q.expiry = parse_date(f[1]);
        q.strike = Strike{std::stod(f[2])};
        q.type = (f[3] == "call") ? OptionType::Call : OptionType::Put;
        q.bid = std::stod(f[4]);
        q.ask = std::stod(f[5]);
        q.last = std::stod(f[6]);
        q.volume = std::stod(f[7]);
        q.open_interest = std::stod(f[8]);
        q.implied_vol_reference = std::stod(f[9]);
        chain.quotes_.push_back(q);
    }

    return chain;
}

Time OptionChain::time_to_expiry(const Quote& q) const {
    return Time{year_fraction_act365(as_of_, q.expiry)};
}

OptionChain OptionChain::filter_liquid(double min_open_interest, double max_relative_spread) const {
    OptionChain filtered;
    filtered.spot_ = spot_;
    filtered.risk_free_rate_ = risk_free_rate_;
    filtered.as_of_ = as_of_;

    for (const auto& q : quotes_) {
        const bool has_two_sided_market = q.bid > 0.0 && q.ask > q.bid;
        const bool has_enough_open_interest = q.open_interest >= min_open_interest;
        const bool has_tight_enough_spread = has_two_sided_market && q.relative_spread() <= max_relative_spread;

        if (has_two_sided_market && has_enough_open_interest && has_tight_enough_spread) {
            filtered.quotes_.push_back(q);
        }
    }

    return filtered;
}

} // namespace volsurface::market
