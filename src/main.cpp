// Driftcoin — Monte Carlo European Option Pricer with Greeks and Black-Scholes benchmark
#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <thread>
#include <chrono>
#include <iomanip>
#include <functional>
#include <atomic>

struct Params {
    double S0;    // spot
    double K;     // strike
    double r;     // risk-free rate
    double q;     // dividend yield
    double sigma; // volatility
    double T;     // maturity (years)
    bool isCall;
};

// Standard normal CDF
double norm_cdf(double x) {
    return 0.5 * std::erfc(-x / std::sqrt(2.0));
}
double norm_pdf(double x) {
    return std::exp(-0.5 * x * x) / std::sqrt(2.0 * M_PI);
}

// Closed-form Black-Scholes price
double black_scholes(const Params& p) {
    double d1 = (std::log(p.S0 / p.K) + (p.r - p.q + 0.5 * p.sigma * p.sigma) * p.T) / (p.sigma * std::sqrt(p.T));
    double d2 = d1 - p.sigma * std::sqrt(p.T);
    if (p.isCall) {
        return p.S0 * std::exp(-p.q * p.T) * norm_cdf(d1) - p.K * std::exp(-p.r * p.T) * norm_cdf(d2);
    } else {
        return p.K * std::exp(-p.r * p.T) * norm_cdf(-d2) - p.S0 * std::exp(-p.q * p.T) * norm_cdf(-d1);
    }
}

// Analytic Greeks (for sanity-check reference, not used for the bump-and-reprice demo)
double bs_delta(const Params& p) {
    double d1 = (std::log(p.S0 / p.K) + (p.r - p.q + 0.5 * p.sigma * p.sigma) * p.T) / (p.sigma * std::sqrt(p.T));
    return p.isCall ? std::exp(-p.q * p.T) * norm_cdf(d1) : std::exp(-p.q * p.T) * (norm_cdf(d1) - 1.0);
}

// Monte Carlo simulation of terminal payoff under GBM, run on a slice of paths.
// Each worker thread gets its own RNG seeded distinctly to avoid correlation.
void simulate_chunk(const Params& p, long nPaths, unsigned seed, double& sumPayoff, double& sumSqPayoff) {
    std::mt19937_64 rng(seed);
    std::normal_distribution<double> normal(0.0, 1.0);
    double drift = (p.r - p.q - 0.5 * p.sigma * p.sigma) * p.T;
    double diffusionCoef = p.sigma * std::sqrt(p.T);
    double localSum = 0.0, localSumSq = 0.0;
    for (long i = 0; i < nPaths; ++i) {
        double z = normal(rng);
        double ST = p.S0 * std::exp(drift + diffusionCoef * z);
        double payoff = p.isCall ? std::max(ST - p.K, 0.0) : std::max(p.K - ST, 0.0);
        localSum += payoff;
        localSumSq += payoff * payoff;
    }
    sumPayoff = localSum;
    sumSqPayoff = localSumSq;
}

struct MCResult {
    double price;
    double stderrPrice;
    double elapsedSeconds;
};

MCResult mc_price(const Params& p, long totalPaths, int nThreads) {
    std::vector<std::thread> threads;
    std::vector<double> sums(nThreads, 0.0), sumSqs(nThreads, 0.0);
    long pathsPerThread = totalPaths / nThreads;

    auto start = std::chrono::high_resolution_clock::now();
    std::random_device rd;
    for (int t = 0; t < nThreads; ++t) {
        unsigned seed = rd() + t * 7919u + 1u;
        long chunk = (t == nThreads - 1) ? (totalPaths - pathsPerThread * (nThreads - 1)) : pathsPerThread;
        threads.emplace_back(simulate_chunk, p, chunk, seed, std::ref(sums[t]), std::ref(sumSqs[t]));
    }
    for (auto& th : threads) th.join();
    auto end = std::chrono::high_resolution_clock::now();
    double elapsed = std::chrono::duration<double>(end - start).count();

    double totalSum = 0.0, totalSumSq = 0.0;
    for (int t = 0; t < nThreads; ++t) { totalSum += sums[t]; totalSumSq += sumSqs[t]; }

    double meanPayoff = totalSum / totalPaths;
    double discounted = std::exp(-p.r * p.T) * meanPayoff;

    double variance = (totalSumSq / totalPaths) - (meanPayoff * meanPayoff);
    double stderrPayoff = std::sqrt(std::max(variance, 0.0) / totalPaths);
    double stderrPrice = std::exp(-p.r * p.T) * stderrPayoff;

    return { discounted, stderrPrice, elapsed };
}

// Bump-and-reprice finite-difference Greeks using Monte Carlo pricer.
// Uses a FIXED random seed base across bumped runs (common random numbers / CRN)
// to reduce variance of the finite difference — standard variance-reduction trick.
struct Greeks { double delta, gamma, vega, theta; };

double mc_price_fixed_seed(Params p, long totalPaths, unsigned baseSeed) {
    std::mt19937_64 rng(baseSeed);
    std::normal_distribution<double> normal(0.0, 1.0);
    double drift = (p.r - p.q - 0.5 * p.sigma * p.sigma) * p.T;
    double diffusionCoef = p.sigma * std::sqrt(p.T);
    double sum = 0.0;
    for (long i = 0; i < totalPaths; ++i) {
        double z = normal(rng);
        double ST = p.S0 * std::exp(drift + diffusionCoef * z);
        double payoff = p.isCall ? std::max(ST - p.K, 0.0) : std::max(p.K - ST, 0.0);
        sum += payoff;
    }
    return std::exp(-p.r * p.T) * (sum / totalPaths);
}

Greeks compute_greeks(const Params& p, long paths) {
    unsigned seed = 42;
    double hS = p.S0 * 0.01;      // bump for delta/gamma
    double hSigma = 0.01;         // bump for vega
    double hT = 1.0 / 365.0;      // bump for theta (1 day)

    Params pUp = p; pUp.S0 += hS;
    Params pDown = p; pDown.S0 -= hS;
    double priceUp = mc_price_fixed_seed(pUp, paths, seed);
    double priceDown = mc_price_fixed_seed(pDown, paths, seed);
    double price0 = mc_price_fixed_seed(p, paths, seed);

    double delta = (priceUp - priceDown) / (2 * hS);
    double gamma = (priceUp - 2 * price0 + priceDown) / (hS * hS);

    Params pVegaUp = p; pVegaUp.sigma += hSigma;
    double priceVegaUp = mc_price_fixed_seed(pVegaUp, paths, seed);
    double vega = (priceVegaUp - price0) / hSigma;

    Params pThetaDown = p; pThetaDown.T -= hT;
    double priceThetaDown = mc_price_fixed_seed(pThetaDown, paths, seed);
    double theta = (priceThetaDown - price0) / hT; // per-year decay rate (negative for long options)

    return { delta, gamma, vega, theta };
}

int main() {
    Params p { 100.0, 100.0, 0.05, 0.0, 0.20, 1.0, true };

    std::cout << std::fixed << std::setprecision(6);
    std::cout << "=== Driftcoin: Monte Carlo Option Pricer ===\n";
    std::cout << "S0=" << p.S0 << " K=" << p.K << " r=" << p.r << " sigma=" << p.sigma
              << " T=" << p.T << " type=" << (p.isCall ? "CALL" : "PUT") << "\n\n";

    double bsPrice = black_scholes(p);
    std::cout << "Black-Scholes closed-form price: " << bsPrice << "\n\n";

    std::cout << "--- Convergence: MC price error vs path count ---\n";
    std::cout << std::left << std::setw(12) << "Paths" << std::setw(16) << "MC Price"
              << std::setw(16) << "Std Error" << std::setw(16) << "Abs Error" << "\n";
    std::vector<long> pathCounts = { 1000, 10000, 100000, 1000000, 5000000 };
    int nThreads = std::max(1u, std::thread::hardware_concurrency());
    for (long n : pathCounts) {
        MCResult res = mc_price(p, n, nThreads);
        double err = std::fabs(res.price - bsPrice);
        std::cout << std::left << std::setw(12) << n << std::setw(16) << res.price
                  << std::setw(16) << res.stderrPrice << std::setw(16) << err << "\n";
    }

    std::cout << "\n--- Threading speedup (5,000,000 paths) ---\n";
    long benchPaths = 5000000;
    MCResult single = mc_price(p, benchPaths, 1);
    MCResult multi = mc_price(p, benchPaths, nThreads);
    std::cout << "Threads available (hardware_concurrency): " << nThreads << "\n";
    std::cout << "Single-thread time: " << single.elapsedSeconds << "s, price=" << single.price << "\n";
    std::cout << "Multi-thread time:  " << multi.elapsedSeconds << "s, price=" << multi.price << "\n";
    std::cout << "Measured speedup:   " << (single.elapsedSeconds / multi.elapsedSeconds) << "x\n";

    std::cout << "\n--- Greeks (bump-and-reprice, Monte Carlo, CRN variance reduction) ---\n";
    Greeks g = compute_greeks(p, 2000000);
    std::cout << "Delta: " << g.delta << " (analytic BS delta: " << bs_delta(p) << ")\n";
    std::cout << "Gamma: " << g.gamma << "\n";
    std::cout << "Vega:  " << g.vega << "\n";
    std::cout << "Theta: " << g.theta << " (per year)\n";

    std::cout << "\n--- Put via Monte Carlo and Black-Scholes (sanity check, same params) ---\n";
    Params pPut = p; pPut.isCall = false;
    double bsPut = black_scholes(pPut);
    MCResult mcPut = mc_price(pPut, 2000000, nThreads);
    std::cout << "BS put price: " << bsPut << ", MC put price: " << mcPut.price
              << ", abs error: " << std::fabs(bsPut - mcPut.price) << "\n";

    return 0;
}
