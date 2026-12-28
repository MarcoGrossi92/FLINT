// test-equilCXX: the Cantera references of the equilibrium sweeps of test-CEA, written to
// reference/<mechanism>.dat (run from test/equilibrium; plotted against <mechanism>/FLINT-CEA.txt by
// eq-verification.py). The same problem as CEA_solve: equilibrium at the internal energy and the density
// of the initial state (UV), from the temperature, density and mass fractions of test-CEA:
//   WD, ZK, TSR-GP-24  T = 1000 K, rho = 3.25 kg/m3, Y_O2 = of/(of+1), Y_CH4 = 1/(of+1),
//                      1000 mixture ratios of from 0.01 to 100 (log spaced)
//   Ecker              T = 3000 K, Y = H2O 0.5, CL2 0.2, H2 0.2, O2 0.1,
//                      1000 pressures from 1e-5 to 100 bar (log spaced), rho = p/(R T)
// Columns: the swept variable (of, or p [Pa]) and the equilibrium temperature [K]. A state without
// equilibrium stops the program (exit code 1) and leaves the reference of the mechanism as it was: the
// file is written to reference/<mechanism>.dat.part and renamed when the sweep is complete.
//   test-equilCXX [name...]   every reference, or the ones named: a mechanism above, or ZK-nozzle
//
// ZK-nozzle, the reference of test-nozzle: the expansion of a rocket nozzle, with the entropy and the total enthalpy of
// the chamber. Chamber: O2/CH4 = 3.2 at 1000 K and 6.5 kg/m3, burnt at constant U and V. The 24 states have densities
// from the chamber's to 1/500 of it (log spaced), once in equilibrium at each point and once with the composition of
// the chamber. Columns: density, then for each of the two flows pressure, temperature, velocity, speed of sound (of the
// gas in equilibrium in the first) and area ratio (area over that of the throat, where density times velocity is largest).

#include "cantera/core.h"
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Cantera;

struct Sweep {
    std::string name, yaml;
    bool pressure;   // false: mixture ratio of O2/CH4 at fixed density; true: pressure at fixed composition
};

// The folder of the external mechanisms of the configure (-DFLINT_EXTERNAL_DIR, src/test/CMakeLists.txt)
#ifndef FLINT_EXTERNAL_DIR
#define FLINT_EXTERNAL_DIR "../../database/external"
#endif

// The folder of a mechanism: database/<name>/ or, for an external mechanism, <FLINT_EXTERNAL_DIR>/<family>/<name>/;
// empty when it is in neither
std::string mechanismDir(const std::string& name)
{
    if (std::filesystem::exists("../../database/" + name + "/phase.txt")) {
        return "../../database/" + name + "/";
    }
    if (std::filesystem::is_directory(FLINT_EXTERNAL_DIR)) {
        for (const auto& family : std::filesystem::directory_iterator(FLINT_EXTERNAL_DIR)) {
            if (std::filesystem::exists(family.path() / name / "phase.txt")) {
                return (family.path() / name).string() + "/";
            }
        }
    }
    return "";
}

struct Station { double p, T, u, a, G; };   // G = rho u, kg/(m2 s)

// The nozzle flow at density rho from a chamber of entropy s, enthalpy h and mass fractions Y
Station nozzleStation(ThermoPhase& gas, double rho, double s, double h, const std::vector<double>& Y, bool equilibrium)
{
    auto state = [&](double r) {
        gas.setMassFractions(Y.data());
        gas.setState_SV(s, 1.0 / r);
        if (equilibrium) {
            gas.equilibrate("SV", "auto", 1e-11);
        }
        return gas.pressure();
    };
    const double d = 1e-3;
    double dp = state(rho * (1 + d)) - state(rho * (1 - d));
    Station x;
    x.p = state(rho);
    x.T = gas.temperature();
    x.u = std::sqrt(std::max(2 * (h - gas.enthalpy_mass()), 0.0));
    x.a = std::sqrt(dp / (2 * d * rho));
    x.G = rho * x.u;
    return x;
}

// reference/ZK-nozzle.dat (see the top of the file)
void nozzle()
{
    const double rho0 = 6.5, of = 3.2, expansion = 500;
    const int N = 24;
    auto sol = newSolution("../../database/ZK/ZK.yaml");
    auto gas = sol->thermo();
    std::vector<double> Y(gas->nSpecies(), 0.0);
    Y[gas->speciesIndex("O2")] = of / (of + 1);
    Y[gas->speciesIndex("CH4")] = 1 / (of + 1);
    gas->setMassFractions(Y.data());
    gas->setState_TD(1000.0, rho0);
    gas->equilibrate("UV", "auto", 1e-11);
    gas->getMassFractions(Y.data());
    const double s = gas->entropy_mass(), h = gas->enthalpy_mass(), p0 = gas->pressure(), T0 = gas->temperature();

    double throat[2];
    for (bool equilibrium : {true, false}) {   // the largest rho u, by golden section on ln(rho)
        const double g = 0.5 * (std::sqrt(5.0) - 1);
        double lo = std::log(rho0 * 0.4), hi = std::log(rho0 * 0.9);
        while (hi - lo > 1e-6) {
            double x1 = hi - g * (hi - lo), x2 = lo + g * (hi - lo);
            if (nozzleStation(*gas, std::exp(x1), s, h, Y, equilibrium).G
                > nozzleStation(*gas, std::exp(x2), s, h, Y, equilibrium).G) {
                hi = x2;
            } else {
                lo = x1;
            }
        }
        throat[equilibrium] = nozzleStation(*gas, std::exp(0.5 * (lo + hi)), s, h, Y, equilibrium).G;
    }

    std::ostringstream out;
    out << "# test-nozzle reference: ZK, test-equilCXX, Cantera " << CANTERA_VERSION << "\n"
        << "# database/ZK/ZK.yaml, nozzle at the entropy and total enthalpy of the chamber; SI units\n"
        << std::setprecision(12) << "# chamber: p = " << p0 << " Pa, T = " << T0 << " K; eq: in equilibrium, fr: frozen\n"
        << "# rho p_eq T_eq u_eq a_eq area_eq p_fr T_fr u_fr a_fr area_fr\n";
    for (int i = 1; i <= N; i++) {
        double rho = rho0 * std::pow(expansion, -double(i) / N);
        out << rho;
        for (bool equilibrium : {true, false}) {
            Station x = nozzleStation(*gas, rho, s, h, Y, equilibrium);
            out << " " << x.p << " " << x.T << " " << x.u << " " << x.a << " " << throat[equilibrium] / x.G;
        }
        out << "\n";
    }
    // written only when every state has been found
    std::ofstream file("reference/ZK-nozzle.dat");
    file << out.str();
    file.close();
    if (!file) {
        throw std::runtime_error("cannot write reference/ZK-nozzle.dat");
    }
    std::cout << "ZK-nozzle: wrote reference/ZK-nozzle.dat (" << N << " states)" << std::endl;
}

int main(int argc, char** argv)
{
    const int N = 1000;
    const std::vector<Sweep> sweeps = {
        {"WD", "WD.yaml", false},
        {"ZK", "ZK.yaml", false},
        {"TSR-GP-24", "TSR-GP-24.yaml", false},
        {"Ecker", "ecker.yaml", true},
    };
    std::vector<std::string> only(argv + 1, argv + argc);

    try {
        std::filesystem::create_directories("reference");
        for (const auto& sw : sweeps) {
            if (!only.empty() && std::find(only.begin(), only.end(), sw.name) == only.end()) {
                continue;
            }
            std::string dir = mechanismDir(sw.name);
            if (dir.empty()) {
                std::cout << "[SKIP] " << sw.name << ": not in database/ nor in " FLINT_EXTERNAL_DIR "/\n";
                continue;
            }
            auto sol = newSolution(dir + sw.yaml);
            auto gas = sol->thermo();
            std::string file = "reference/" + sw.name + ".dat";
            std::string part = file + ".part";
            std::ofstream out(part);
            out << "# test-CEA reference: " << sw.name << ", test-equilCXX, Cantera " << CANTERA_VERSION << "\n"
                << "# database/" << sw.name << "/" << sw.yaml << ", equilibrium at constant U and V (UV)\n"
                << (sw.pressure ? "# p [Pa]  T_eq [K]\n" : "# of = Y_O2/Y_CH4  T_eq [K]\n")
                << std::setprecision(17);
            // the composition too, at one state in ten
            bool composition = (sw.name == "ZK");
            std::ostringstream species;
            species << "# test-CEA reference: equilibrium mass fractions of " << sw.name << ", as " << sw.name << ".dat\n# of";
            for (const auto& name : gas->speciesNames()) {
                species << " " << name;
            }
            species << "\n" << std::setprecision(10);
            for (int i = 0; i < N; i++) {
                double x;
                if (sw.pressure) {
                    x = 1e5 * 1e-5 * std::pow(10.0, i * std::log10(100.0 / 1e-5) / (N - 1));
                    gas->setState_TPY(3000.0, x, "H2O:0.5, CL2:0.2, H2:0.2, O2:0.1");
                } else {
                    x = 0.01 * std::pow(100.0 / 0.01, double(i) / (N - 1));
                    std::vector<double> Y(gas->nSpecies(), 0.0);
                    Y[gas->speciesIndex("O2")] = x / (x + 1);
                    Y[gas->speciesIndex("CH4")] = 1 / (x + 1);
                    gas->setMassFractions(Y.data());
                    gas->setState_TD(1000.0, 3.25);
                }
                try {
                    gas->equilibrate("UV");
                } catch (CanteraError& err) {
                    out.close();
                    std::filesystem::remove(part);
                    std::ostringstream what;
                    what << sw.name << ": no equilibrium at " << (sw.pressure ? "p = " : "of = ") << x
                         << " (state " << i + 1 << " of " << N << "), " << file << " left as it was\n"
                         << err.what();
                    throw std::runtime_error(what.str());
                }
                out << x << "\t" << gas->temperature() << "\n";
                if (composition && i % 10 == 0) {
                    species << x;
                    for (size_t k = 0; k < gas->nSpecies(); k++) {
                        species << " " << gas->massFraction(k);
                    }
                    species << "\n";
                }
            }
            out.close();
            if (composition) {
                std::ofstream("reference/" + sw.name + "-species.dat") << species.str();
            }
            if (!out) {
                throw std::runtime_error("cannot write " + part);
            }
            std::filesystem::rename(part, file);
            std::cout << sw.name << ": wrote " << file << " (" << N << " states)" << std::endl;
        }
        if (only.empty() || std::find(only.begin(), only.end(), "ZK-nozzle") != only.end()) {
            nozzle();
        }
        appdelete();
        return 0;
    } catch (std::exception& err) {
        std::cerr << err.what() << std::endl;
        appdelete();
        return EXIT_FAILURE;
    }
}
