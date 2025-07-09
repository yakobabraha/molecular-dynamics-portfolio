// ────────────────────────────────────────────────────────────────────────────
// tests/ThermostatTest.cpp
// ────────────────────────────────────────────────────────────────────────────
#include <gtest/gtest.h>
#include <complex>

#include "Thermostat.h"
#include "DirectSumContainer.h"          // einfacher Container ohne LC-Logik
#include "Particle.h"                    // dein Partikel-Typ

using PC = DirectSumContainer;
constexpr double kB = 1.0;               // in MolSim ist kB = 1 gesetzt

// ────────────────────────────────────────────────────────────────────────────
// Hilfsfunktion: füllt den Container mit N identischen Partikeln
// ────────────────────────────────────────────────────────────────────────────
static void fillContainer(PC& c, int N, double mass, const std::array<double,3>& v)
{
    for (int i = 0; i < N; ++i)
    {
        Particle p({0, 0, 0}, v, mass, 5, 0.5, 0);
        c.addParticle(p);
    }
}

// --- Test 1: BrownianKick erzeugt korrektes Anfangs-Temperaturniveau
TEST(VelocityScalingThermostat, BrownianKickSetsCorrectTemperature)
{
    const int    N       = 50'000;       // viele Partikel → gute Statistik
    const double mass    = 1.0;
    const double T_init  = 2.5;

    ThermostatConfig cfg;
    cfg.T_init       = T_init;
    cfg.n_step = 0;                // egal
    cfg.brownianInit = true;

    PC container {};
    fillContainer(container, N, mass, {0,0,0});

    VelocityScalingThermostat th(cfg);
    th.brownianKick(container);

    // ⟨E_kin⟩ = 3/2 k_B T  ⇒  T = 2/3 * ⟨E_kin⟩/k_B
    double E_tot = 0.0;
    container.forEachParticle([&](Particle& p){
        const auto& v = p.getV();
        E_tot += 0.5 * p.getM() * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    });

    double T_meas = (2.0/3.0) * (E_tot / N) / kB;
    EXPECT_NEAR(T_meas, T_init, 1e-4)   << "BrownianKick temperature mismatch";
}

// --- Test 2: Sofortige Skalierung (kein Gradual) auf Ziel-Temperatur
TEST(VelocityScalingThermostat, ScalesInstantlyToTargetTemperature)
{
    const int    N       = 10'000;
    const double mass    = 1.0;
    const double T_init  = 1.0;
    const double T_trg   = 5.0;

    // initiale Geschwindigkeit so wählen, dass T_init herauskommt
    double v_mag = std::sqrt(3*kB*T_init/mass);
    PC c {};
    fillContainer(c, N, mass, {v_mag,0,0});

    ThermostatConfig cfg;
    cfg.n_step = 1;         // wende Thermostat in jedem Schritt an
    cfg.T_target     = T_trg;
    cfg.gradual      = false;     // sofortige Skalierung

    VelocityScalingThermostat th(cfg);

    /* iteration 0 → Thermostat aktiv */
    th(c, 0);

    // Temperatur nach Skalierung prüfen
    double E_tot = 0.0;
    c.forEachParticle([&](Particle& p){
        const auto& v = p.getV();
        E_tot += 0.5 * p.getM() * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    });

    double T_meas = (2.0/3.0) * (E_tot / N) / kB;
    EXPECT_NEAR(T_meas, T_trg, 1e-3);
}

// --- Test 3: Graduales Abkühlen/Erwärmen (delta_T Schrittweise)
TEST(VelocityScalingThermostat, GradualScheduling)
{
    const int    N       = 1000;
    const double mass    = 1.0;
    const double T_init  = 1.0;
    const double delta_T = 0.5;
    const double T_trg   = 4.0;      // erreicht nach 6-Schritten (1.0→3.5)

    double v_mag = std::sqrt(3*kB*T_init/mass);
    PC c {};
    fillContainer(c, N, mass, {v_mag,0,0});

    ThermostatConfig cfg;
    cfg.T_target     = T_trg;
    cfg.T_init       = T_init;
    cfg.gradual      = true;
    cfg.dT_max     = delta_T;
    cfg.n_step = 1;

    VelocityScalingThermostat th(cfg);

    for (int iter=0; iter<5; ++iter) th(c, iter);

    // Nach 5 Anwendungen: erwartetes Target = 1.0 + 5*0.5 = 3.5
    const double T_expected = 3.5;

    double E_tot = 0.0;
    c.forEachParticle([&](Particle& p){
        const auto& v = p.getV();
        E_tot += 0.5 * p.getM() * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    });
    double T_meas = (2.0/3.0) * (E_tot / N) / kB;

    EXPECT_NEAR(T_meas, T_expected, 2e-2);
}

TEST(VelocityScalingThermostat, GradualCoolingToTarget) {
    const int    N        = 1000;
    const double mass     = 1.0;
    const double T_init   = 4.0;
    const double T_target = 1.0;
    const double delta_T  = 0.5;

    double v_mag = std::sqrt(3*kB*T_init/mass);
    PC c {};
    fillContainer(c, N, mass, {v_mag, 0, 0});

    ThermostatConfig cfg;
    cfg.T_init    = T_init;
    cfg.T_target  = T_target;
    cfg.gradual   = true;
    cfg.dT_max    = delta_T;
    cfg.n_step    = 1;

    VelocityScalingThermostat th(cfg);

    for (int step = 0; step < 6; ++step)
        th(c, step);  // apply for 6 steps: 4.0 → 1.0 (exactly)

    double E_tot = 0.0;
    c.forEachParticle([&](Particle& p){
        const auto& v = p.getV();
        E_tot += 0.5 * p.getM() * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    });

    double T_meas = (2.0/3.0) * (E_tot / N) / kB;
    EXPECT_NEAR(T_meas, T_target, 1e-3);
}

TEST(VelocityScalingThermostat, HoldsTargetTemperatureAfterReaching) {
    const int    N        = 1000;
    const double mass     = 1.0;
    const double T_target = 2.0;

    double v_mag = std::sqrt(3*kB*T_target/mass);
    PC c {};
    fillContainer(c, N, mass, {v_mag, 0, 0});

    ThermostatConfig cfg;
    cfg.T_init    = T_target;
    cfg.T_target  = T_target;
    cfg.gradual   = true;
    cfg.dT_max    = 0.1;
    cfg.n_step    = 1;

    VelocityScalingThermostat th(cfg);

    for (int step = 0; step < 10; ++step)
        th(c, step);

    double E_tot = 0.0;
    c.forEachParticle([&](Particle& p){
        const auto& v = p.getV();
        E_tot += 0.5 * p.getM() * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    });

    double T_meas = (2.0/3.0) * (E_tot / N) / kB;
    EXPECT_NEAR(T_meas, T_target, 1e-4);
}

TEST(VelocityScalingThermostat, BrownianKickWithMixedMasses) {
    const int    N_light = 1000;
    const int    N_heavy = 1000;
    const double m1 = 1.0;
    const double m2 = 4.0;
    const double T_init = 2.0;

    ThermostatConfig cfg;
    cfg.T_init       = T_init;
    cfg.brownianInit = true;

    PC c {};
    fillContainer(c, N_light, m1, {0, 0, 0});
    fillContainer(c, N_heavy, m2, {0, 0, 0});

    VelocityScalingThermostat th(cfg);
    th.brownianKick(c);

    double E_tot = 0.0;
    c.forEachParticle([&](Particle& p) {
        const auto& v = p.getV();
        E_tot += 0.5 * p.getM() * (v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    });

    double T_meas = (2.0 / 3.0) * (E_tot / (N_light + N_heavy)) / kB;
    EXPECT_NEAR(T_meas, T_init, 1e-4);
}
