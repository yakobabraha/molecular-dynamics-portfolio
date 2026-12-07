// ThermoStatsCalculator.cpp

#include "ThermoStatsCalculator.h"
#include <cmath>
#include <algorithm>

ThermoStatsCalculator::ThermoStatsCalculator(double Lx_, double Ly_, double Lz_)
        : Lx(Lx_), Ly(Ly_), Lz(Lz_)
{ }

double ThermoStatsCalculator::computeDiffusion(ParticleContainer& container) {
    const size_t N = container.getParticleNum();

    // First call: record reference positions
    if (refPos.empty()) {
        refPos.resize(N);
        size_t idx = 0;
        container.forEachParticle([&](Particle& p){
            auto const& x = p.getX();        // std::array<double,3>
            refPos[idx] = x;
            ++idx;
        });
        return 0.0;
    }

    // Compute displacements & build new reference
    std::vector<std::array<double,3>> newRef(N);
    double sum2 = 0.0;
    size_t idx = 0;

    container.forEachParticle([&](Particle& p){
        auto const& x = p.getX();
        std::array<double,3> dx;

        for (int d = 0; d < 3; ++d) {
            double delta = x[d] - refPos[idx][d];
            double L = (d==0 ? Lx : (d==1 ? Ly : Lz));
            // minimum‐image unwrapping
            delta -= std::round(delta / L) * L;
            dx[d] = delta;
            newRef[idx][d] = x[d];
        }

        sum2 += dx[0]*dx[0] + dx[1]*dx[1] + dx[2]*dx[2];
        ++idx;
    });

    // swap in the new references
    refPos.swap(newRef);
    return sum2 / static_cast<double>(N);
}

std::vector<double> ThermoStatsCalculator::computeRDF(
        ParticleContainer& container, double rMax, double dr)
{
    const size_t N = container.getParticleNum();
    size_t nBins = static_cast<size_t>(std::floor(rMax / dr));
    std::vector<size_t> hist(nBins, 0);

    // accumulate pair‐wise distances
    size_t i = 0;
    container.forEachParticle([&](Particle& pi) {
        size_t j = 0;
        container.forEachParticle([&](Particle& pj) {
            if (j <= i) {
                j++;
                return;
            }
            auto const& xi = pi.getX();
            auto const& xj = pj.getX();

            double dx = xi[0] - xj[0];
            dx -= std::round(dx / Lx) * Lx;
            double dy = xi[1] - xj[1];
            dy -= std::round(dy / Ly) * Ly;
            double dz = xi[2] - xj[2];
            dz -= std::round(dz / Lz) * Lz;

            double r = std::sqrt(dx*dx + dy*dy + dz*dz);
            if (r < rMax) {
                size_t bin = static_cast<size_t>(r / dr);
                hist[bin]++;
            }
            j++;
        }, true);
        i++;
    }, true);

    // normalize to g(r)
    double vol = Lx * Ly * Lz;
    double rho = static_cast<double>(N) / vol;
    std::vector<double> g(nBins, 0.0);

    for (size_t b = 0; b < nBins; ++b) {
        double r1 = b * dr;
        double r2 = r1 + dr;
        double shellVol = (4.0/3.0) * std::acos(-1.0) * (std::pow(r2,3) - std::pow(r1,3));
        double norm = static_cast<double>(N) * rho * shellVol;
        if (norm > 0.0) {
            g[b] = static_cast<double>(hist[b]) / norm;
        }
    }

    return g;
}
