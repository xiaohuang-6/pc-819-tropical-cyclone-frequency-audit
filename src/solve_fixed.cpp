#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846264338327950288;
constexpr int kProblemId = 819;
constexpr int kNumBasins = 6;
constexpr int kDaysPerYear = 365;
constexpr int kDefaultYears = 64;
constexpr int kMaxSteps = 48;
constexpr double kDtDays = 0.25;
constexpr double kStormThreshold = 17.0;
constexpr double kDecayThreshold = 2.0;
constexpr double kRandomLossProb = 0.03;

uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

enum class SeedMode {
    kLegacy,  // exact archive seed: 1000003 * pc + rep (collides across control cases)
    kFixed    // injective, well-mixed per-(pc, case, rep) seed via splitmix64
};

uint64_t make_seed(int pc, int c, int rep, SeedMode mode) {
    if (mode == SeedMode::kLegacy) {
        return 1000003ULL * static_cast<uint64_t>(pc) + static_cast<uint64_t>(rep);
    }
    const uint64_t key =
        (static_cast<uint64_t>(pc) << 40) ^
        (static_cast<uint64_t>(c) << 32) ^
        static_cast<uint64_t>(rep);
    return splitmix64(key);
}

struct Config {
    int pc = kProblemId;
    int task = 0;
    int runs = 4096;
    int years = kDefaultYears;
    bool quick = false;
    bool thresholds = false;
    bool all_controls_once = false;
    int single_case = -1;
    int rep_start = 0;
    int rep_count = -1;
    SeedMode seed_mode = SeedMode::kFixed;
    std::string out_path;
};

struct Run {
    int pc = kProblemId;
    int c = 0;
    int a = 0;
    int b = 0;
    int rep = 0;
    int years = kDefaultYears;
    bool thresholds = false;
    std::mt19937_64 rng;
    std::normal_distribution<double> normal;

    Run(int n, int case_id, int r, int yrs, SeedMode mode, bool track_th)
        : pc(n),
          c(case_id),
          a(case_id % 4),
          b(case_id / 4),
          rep(r),
          years(yrs),
          thresholds(track_th),
          rng(make_seed(n, case_id, r, mode)) {}

    double U() { return std::generate_canonical<double, 53>(rng); }
    double G() { return normal(rng); }
};

struct BasinStats {
    std::vector<int64_t> seed_counts;
    std::vector<int64_t> storm_counts;
    std::vector<double> sum_delay_days;
    std::vector<double> annual_seeds;
    std::vector<double> annual_storms;
    std::vector<double> delay_days;
    std::vector<int64_t> lmi_exceed;  // optional thresholds: {7, 9, 11, 13, 15, 17}
    std::vector<int64_t> lmi_total;
    int zero_storm_basins = 0;
};

BasinStats simulate_storms(Run& r) {
    static constexpr double kLmiGrid[6] = {7.0, 9.0, 11.0, 13.0, 15.0, 17.0};
    const double delta = static_cast<double>(r.a - 1);
    const double supply_p = r.b ? 0.07 : 0.04;

    BasinStats st;
    st.seed_counts.assign(kNumBasins, 0);
    st.storm_counts.assign(kNumBasins, 0);
    st.sum_delay_days.assign(kNumBasins, 0.0);
    st.annual_seeds.assign(kNumBasins, 0.0);
    st.annual_storms.assign(kNumBasins, 0.0);
    st.delay_days.assign(kNumBasins, std::numeric_limits<double>::quiet_NaN());
    if (r.thresholds) {
        st.lmi_exceed.assign(6, 0);
        st.lmi_total.assign(6, 0);
    }

    const int total_days = r.years * kDaysPerYear;
    for (int basin = 0; basin < kNumBasins; ++basin) {
        const double area = (0.7 + 0.25 * static_cast<double>(basin % 3)) * 1.0e7;
        const double shift = (basin >= 4) ? 182.0 : 0.0;
        for (int t = 0; t < total_days; ++t) {
            const double f = 0.5 + 0.5 * std::cos(2.0 * kPi * (static_cast<double>(t) - 230.0 - shift) / 365.0);
            const double lam = area * f / (1.0e6 * 5.0) * supply_p;
            std::poisson_distribution<int> pois(lam);
            int k = pois(r.rng);
            st.seed_counts[basin] += k;
            while (k-- > 0) {
                double v = 4.0 + 3.0 * r.U();
                double moist = 0.5 + 0.4 * r.U();
                const double shear = 5.0 + 16.0 * r.U();
                const double sst = 26.0 + 3.0 * f + delta;
                double vmax = v;
                bool formed = false;
                for (int j = 1; j <= kMaxSteps; ++j) {
                    moist = std::clamp(moist + 0.08 * (0.85 - moist) + 0.06 * r.G(), 0.0, 1.0);
                    v += kDtDays * ((0.18 * (sst - 25.0) * moist - 0.017 * shear - 0.1) * v - 0.004 * v * v) + 0.7 * r.G();
                    if (v > vmax) vmax = v;
                    if (v > kStormThreshold) {
                        st.storm_counts[basin] += 1;
                        st.sum_delay_days[basin] += static_cast<double>(j) * kDtDays;
                        formed = true;
                        break;
                    }
                    if (v < kDecayThreshold || r.U() < kRandomLossProb) {
                        break;
                    }
                }
                if (r.thresholds) {
                    for (int m = 0; m < 6; ++m) {
                        if (vmax > kLmiGrid[m]) {
                            st.lmi_exceed[m] += 1;
                            if (formed) st.lmi_total[m] += 1;
                        }
                    }
                }
            }
        }
    }

    for (int i = 0; i < kNumBasins; ++i) {
        st.annual_seeds[i] = static_cast<double>(st.seed_counts[i]) / static_cast<double>(r.years);
        st.annual_storms[i] = static_cast<double>(st.storm_counts[i]) / static_cast<double>(r.years);
        if (st.storm_counts[i] > 0) {
            st.delay_days[i] = st.sum_delay_days[i] / static_cast<double>(st.storm_counts[i]);
        } else {
            st.zero_storm_basins += 1;
        }
    }
    return st;
}

int parse_int(const std::string& s, const std::string& flag) {
    size_t pos = 0;
    const long long v = std::stoll(s, &pos);
    if (pos != s.size() || v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max()) {
        throw std::invalid_argument("Invalid integer for " + flag + ": " + s);
    }
    return static_cast<int>(v);
}

void write_double_or_null(std::ostream& os, double x) {
    if (std::isfinite(x)) {
        os << x;
    } else {
        os << "null";
    }
}

void write_row_json(std::ostream& os, int c, int rep, const BasinStats& st, bool legacy_format, bool thresholds) {
    os << std::setprecision(legacy_format ? 9 : 15);
    os << "{\"case\":" << c << ",\"rep\":" << rep;
    os << ",\"annualSeeds\":[";
    for (int i = 0; i < kNumBasins; ++i) os << (i ? "," : "") << st.annual_seeds[i];
    os << "],\"annualStorms\":[";
    for (int i = 0; i < kNumBasins; ++i) os << (i ? "," : "") << st.annual_storms[i];
    os << "],\"delayDays\":[";
    for (int i = 0; i < kNumBasins; ++i) {
        os << (i ? "," : "");
        if (legacy_format) {
            os << (std::isfinite(st.delay_days[i]) ? st.delay_days[i] : 0.0);
        } else {
            write_double_or_null(os, st.delay_days[i]);
        }
    }
    os << "]";
    if (!legacy_format) {
        os << ",\"seedCounts\":[";
        for (int i = 0; i < kNumBasins; ++i) os << (i ? "," : "") << st.seed_counts[i];
        os << "],\"stormCounts\":[";
        for (int i = 0; i < kNumBasins; ++i) os << (i ? "," : "") << st.storm_counts[i];
        os << "],\"sumDelayDays\":[";
        for (int i = 0; i < kNumBasins; ++i) os << (i ? "," : "") << st.sum_delay_days[i];
        os << "],\"zeroStormBasins\":" << st.zero_storm_basins;
    }
    if (thresholds) {
        os << ",\"lmiExceed\":[";
        for (int m = 0; m < 6; ++m) os << (m ? "," : "") << st.lmi_exceed[m];
        os << "],\"lmiFormed\":[";
        for (int m = 0; m < 6; ++m) os << (m ? "," : "") << st.lmi_total[m];
        os << "]";
    }
    os << "}";
}

Config parse_args(int argc, char** argv) {
    Config cfg;
    const char* env_runs = std::getenv("RUNS");
    if (env_runs != nullptr && *env_runs != '\0') {
        cfg.runs = parse_int(env_runs, "RUNS");
    }
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        auto need = [&](const std::string& flag) -> std::string {
            if (i + 1 >= argc) throw std::invalid_argument("Missing value for " + flag);
            return argv[++i];
        };
        if (arg == "--task") {
            cfg.task = parse_int(need(arg), arg);
        } else if (arg == "--runs") {
            cfg.runs = parse_int(need(arg), arg);
        } else if (arg == "--years") {
            cfg.years = parse_int(need(arg), arg);
        } else if (arg == "--out") {
            cfg.out_path = need(arg);
        } else if (arg == "--case") {
            cfg.single_case = parse_int(need(arg), arg);
        } else if (arg == "--rep-start") {
            cfg.rep_start = parse_int(need(arg), arg);
        } else if (arg == "--rep-count") {
            cfg.rep_count = parse_int(need(arg), arg);
        } else if (arg == "--seed-mode") {
            const std::string m = need(arg);
            if (m == "legacy") cfg.seed_mode = SeedMode::kLegacy;
            else if (m == "fixed") cfg.seed_mode = SeedMode::kFixed;
            else throw std::invalid_argument("Unknown --seed-mode: " + m);
        } else if (arg == "--quick") {
            cfg.quick = true;
            cfg.all_controls_once = true;
            cfg.years = 1;
        } else if (arg == "--thresholds") {
            cfg.thresholds = true;
        } else if (arg == "--help") {
            std::cout << "Usage: solve_fixed --out PATH [--task 0..3] [--runs N] [--years Y]\n"
                      << "                   [--case 0..7 --rep-start R --rep-count K]\n"
                      << "                   [--seed-mode fixed|legacy] [--quick] [--thresholds]\n";
            std::exit(0);
        } else {
            throw std::invalid_argument("Unknown argument: " + arg);
        }
    }
    if (cfg.out_path.empty()) throw std::invalid_argument("--out PATH is required");
    if (cfg.task < 0 || cfg.task > 3) throw std::invalid_argument("--task must be in 0..3");
    if (cfg.runs <= 0) throw std::invalid_argument("--runs must be positive");
    if (cfg.years <= 0) throw std::invalid_argument("--years must be positive");
    if (cfg.single_case != -1 && (cfg.single_case < 0 || cfg.single_case > 7)) {
        throw std::invalid_argument("--case must be in 0..7");
    }
    if (cfg.rep_start < 0) throw std::invalid_argument("--rep-start must be >= 0");
    return cfg;
}

}  // namespace

int main(int argc, char** argv) {
    try {
        const Config cfg = parse_args(argc, argv);
        std::vector<std::pair<int, int>> jobs;
        if (cfg.all_controls_once) {
            for (int c = 0; c < 8; ++c) jobs.emplace_back(c, 0);
        } else if (cfg.single_case >= 0) {
            const int k = (cfg.rep_count > 0) ? cfg.rep_count : cfg.runs;
            for (int r = 0; r < k; ++r) jobs.emplace_back(cfg.single_case, cfg.rep_start + r);
        } else {
            for (int i = 0; i < cfg.runs; ++i) {
                jobs.emplace_back(cfg.task * 2 + (i % 2), cfg.rep_start + (i / 2));
            }
        }

        const bool legacy_fmt = (cfg.seed_mode == SeedMode::kLegacy);
        std::ofstream f(cfg.out_path);
        if (!f) throw std::runtime_error("Cannot open output file: " + cfg.out_path);
        f << "{\"problem\":\"PC-" << cfg.pc << "\",\"task\":" << cfg.task
          << ",\"seed_mode\":\"" << (legacy_fmt ? "legacy" : "fixed")
          << "\",\"years\":" << cfg.years
          << ",\"requested\":" << jobs.size()
          << ",\"emitted\":" << jobs.size()
          << ",\"failed\":0,\"cases\":[";

        for (size_t i = 0; i < jobs.size(); ++i) {
            const auto [c, rep] = jobs[i];
            Run r(cfg.pc, c, rep, cfg.years, cfg.seed_mode, cfg.thresholds);
            const BasinStats st = simulate_storms(r);
            if (i > 0) f << ",";
            write_row_json(f, c, rep, st, legacy_fmt, cfg.thresholds);
            f << "\n";
        }
        f << "]}\n";
        f.close();
        if (!f) throw std::runtime_error("Write failed: " + cfg.out_path);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "ERROR: " << e.what() << "\n";
        return 2;
    }
}
