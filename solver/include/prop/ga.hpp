// ga.hpp — a small, general real-coded genetic algorithm (C++20).
// Generic over an objective: maximize fitness(genome). Bounds-constrained,
// tournament selection, BLX-alpha crossover, Gaussian mutation, elitism.
// Deterministic (seeded) and OpenMP-parallel over the population's fitness eval.
#pragma once
#include <vector>
#include <random>
#include <algorithm>
#include <functional>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace prop {

using Genome = std::vector<double>;

struct GAConfig {
    int    pop_size   = 48;
    int    generations = 60;
    int    tournament = 3;
    int    elite      = 2;
    double p_cross    = 0.9;
    double blx_alpha  = 0.4;
    double p_mut      = 0.15;   // per-gene mutation probability
    double mut_sigma  = 0.12;   // fraction of gene range
    unsigned seed     = 12345;
};

struct GAReport {
    Genome best;
    double best_fitness = -std::numeric_limits<double>::infinity();
    std::vector<double> history;   // best fitness per generation
};

class GeneticOptimizer {
public:
    GeneticOptimizer(Genome lo, Genome hi, std::function<double(const Genome&)> obj,
                     GAConfig cfg = {})
        : lo_(std::move(lo)), hi_(std::move(hi)), obj_(std::move(obj)), cfg_(cfg) {}

    GAReport run() {
        const int P = cfg_.pop_size;
        const int G = static_cast<int>(lo_.size());
        std::mt19937 rng(cfg_.seed);
        std::uniform_real_distribution<double> uni(0.0, 1.0);

        std::vector<Genome> pop(P, Genome(G));
        for (auto& ind : pop)
            for (int g = 0; g < G; ++g)
                ind[g] = lo_[g] + uni(rng) * (hi_[g] - lo_[g]);

        std::vector<double> fit(P);
        eval_population(pop, fit);

        GAReport rep;
        update_best(pop, fit, rep);
        rep.history.push_back(rep.best_fitness);

        for (int gen = 1; gen < cfg_.generations; ++gen) {
            std::vector<Genome> next;
            next.reserve(P);

            // elitism: carry best `elite` individuals
            std::vector<int> order(P);
            for (int i = 0; i < P; ++i) order[i] = i;
            std::sort(order.begin(), order.end(),
                      [&](int a, int b){ return fit[a] > fit[b]; });
            for (int e = 0; e < cfg_.elite && e < P; ++e)
                next.push_back(pop[order[e]]);

            while (static_cast<int>(next.size()) < P) {
                const Genome& p1 = pop[tournament(fit, rng, uni)];
                const Genome& p2 = pop[tournament(fit, rng, uni)];
                Genome child = (uni(rng) < cfg_.p_cross) ? crossover(p1, p2, rng, uni)
                                                         : p1;
                mutate(child, rng, uni);
                clamp(child);
                next.push_back(std::move(child));
            }

            pop.swap(next);
            eval_population(pop, fit);
            update_best(pop, fit, rep);
            rep.history.push_back(rep.best_fitness);
        }
        return rep;
    }

private:
    Genome lo_, hi_;
    std::function<double(const Genome&)> obj_;
    GAConfig cfg_;

    void eval_population(const std::vector<Genome>& pop, std::vector<double>& fit) {
        const int P = static_cast<int>(pop.size());
        fit.resize(P);
        #pragma omp parallel for schedule(dynamic)
        for (int i = 0; i < P; ++i)
            fit[i] = obj_(pop[i]);
    }

    template <class RNG, class U>
    int tournament(const std::vector<double>& fit, RNG& rng, U& uni) {
        const int P = static_cast<int>(fit.size());
        int best = static_cast<int>(uni(rng) * P) % P;
        for (int t = 1; t < cfg_.tournament; ++t) {
            int cand = static_cast<int>(uni(rng) * P) % P;
            if (fit[cand] > fit[best]) best = cand;
        }
        return best;
    }

    template <class RNG, class U>
    Genome crossover(const Genome& a, const Genome& b, RNG& rng, U& uni) {
        const int G = static_cast<int>(a.size());
        Genome c(G);
        for (int g = 0; g < G; ++g) {
            const double lo = std::min(a[g], b[g]);
            const double hi = std::max(a[g], b[g]);
            const double d  = hi - lo;
            const double x0 = lo - cfg_.blx_alpha * d;
            const double x1 = hi + cfg_.blx_alpha * d;
            c[g] = x0 + uni(rng) * (x1 - x0);
        }
        return c;
    }

    template <class RNG, class U>
    void mutate(Genome& c, RNG& rng, U& uni) {
        std::normal_distribution<double> nd(0.0, 1.0);
        const int G = static_cast<int>(c.size());
        for (int g = 0; g < G; ++g)
            if (uni(rng) < cfg_.p_mut)
                c[g] += nd(rng) * cfg_.mut_sigma * (hi_[g] - lo_[g]);
    }

    void clamp(Genome& c) {
        for (std::size_t g = 0; g < c.size(); ++g)
            c[g] = std::clamp(c[g], lo_[g], hi_[g]);
    }

    void update_best(const std::vector<Genome>& pop, const std::vector<double>& fit,
                     GAReport& rep) {
        for (std::size_t i = 0; i < pop.size(); ++i)
            if (fit[i] > rep.best_fitness) { rep.best_fitness = fit[i]; rep.best = pop[i]; }
    }
};

} // namespace prop
