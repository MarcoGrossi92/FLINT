// test-batchCXX: constant-volume batch reactor with Cantera (IdealGasReactor) for the cases of
// test/batch/cases.txt, the counterpart of test-batchF. Run from test/batch:
//   test-batchCXX                        asks for the mode, then runs every case
//   test-batchCXX verification           every case, 1000 steps: <case>/batch-CXX.dat (time, temperature) and
//                                        <case>/species-CXX.dat (time, mass fractions)
//   test-batchCXX performance            every case, timed: comp-batch-cantera.dat (case, smallest and median CPU time
//                                        of a run [s], final temperature from the initial temperature of the case
//                                        [K]). The time of a run is the mean over 21 initial temperatures, as in
//                                        test-batchF. Options: --rtol=<value>, --atol=<value> (default 1e-7, 1e-12),
//                                        --calls=<n>: the run in n calls, with the integrator restarted at each one
//   test-batchCXX --reference [case...]  the references of test-batchF check, reference/<case>.dat
//                                        (every case, or the cases named), 1000 steps
// Verification and references at rtol 1e-10, atol 1e-15: with an absolute tolerance of 1e-7 on the mass
// fractions CVODE does not resolve the radicals that start at 0 (Gerlinger did not ignite in 2e-4 s).
// Cantera reads element-standard-entropies.yaml (the standard entropies of the elements) from the working
// directory, test/batch.

#include "cantera/zerodim.h"
#include "cantera/base/global.h"
#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace Cantera;

struct BatchCase {
    std::string name, yaml, composition;
    double tend = 0, p = 0, T = 0;
};

// The cases of cases.txt (format in its header); the species:value tokens become one Cantera
// composition string.
std::vector<BatchCase> readCases(const std::string& file)
{
    std::ifstream in(file);
    if (!in) {
        throw std::runtime_error("cannot open " + file + " (run from test/batch)");
    }
    std::vector<BatchCase> cases;
    std::string line;
    while (std::getline(in, line)) {
        std::istringstream tokens(line);
        BatchCase c;
        std::string general, y;
        if (!(tokens >> c.name) || c.name[0] == '#') {
            continue;
        }
        if (!(tokens >> c.yaml >> general >> c.tend >> c.p >> c.T)) {
            throw std::runtime_error(file + ": a case is: case yaml general tend p T species:Y ...: " + line);
        }
        while (tokens >> y) {
            c.composition += (c.composition.empty() ? "" : ", ") + y;
        }
        cases.push_back(c);
    }
    return cases;
}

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

// Integrates one case and returns (time, T) at nsteps equal steps up to tend, and the CPU time.
std::vector<std::pair<double, double>> runCase(const BatchCase& c, std::shared_ptr<Solution> sol, int nsteps,
                                               double rtol, double atol, double& elapsed, bool restart = false,
                                               std::ostream* species = nullptr)
{
    sol->thermo()->setState_TPY(c.T, c.p, c.composition);
    auto reactor = newReactorBase("IdealGasReactor", sol);
    ReactorNet sim(reactor);
    sim.setTolerances(rtol, atol);
    sim.setMaxSteps(1000000);

    std::vector<std::pair<double, double>> timeTemp;
    timeTemp.reserve(nsteps);
    double dt = c.tend / nsteps;
    double time = 0.0;
    std::clock_t t0 = std::clock();
    for (int i = 0; i < nsteps; i++) {
        if (restart && i > 0) {
            sim.reinitialize();
        }
        time += dt;
        sim.advance(time);
        if (species) {
            *species << time;
            for (size_t k = 0; k < sol->thermo()->nSpecies(); k++) {
                *species << " " << reactor->massFraction(k);
            }
            *species << "\n";
        }
        timeTemp.emplace_back(time, reactor->temperature());
    }
    elapsed = double(std::clock() - t0) / CLOCKS_PER_SEC;
    return timeTemp;
}

int main(int argc, char** argv)
{
    const int nstepsVerification = 1000;
    const double rtolTight = 1e-10, atolTight = 1e-15;   // verification and references
    double rtolPerf = 1e-7, atolPerf = 1e-12;            // performance: RT and AT of test-batchF
    int calls = 1;

    try {
        std::vector<std::string> args(argv + 1, argv + argc);
        for (auto a = args.begin(); a != args.end();) {
            if (a->rfind("--atol=", 0) == 0) {
                atolPerf = std::stod(a->substr(7));
                a = args.erase(a);
            } else if (a->rfind("--rtol=", 0) == 0) {
                rtolPerf = std::stod(a->substr(7));
                a = args.erase(a);
            } else if (a->rfind("--calls=", 0) == 0) {
                calls = std::max(1, std::stoi(a->substr(8)));
                a = args.erase(a);
            } else {
                ++a;
            }
        }
        std::string mode = args.empty() ? "" : args[0];
        if (mode.empty()) {
            int sim_type = 0;
            std::cout << "What kind of simulation do you want to run?\n";
            std::cout << "1) verification\n";
            std::cout << "2) performance\n";
            std::cin >> sim_type;
            if (sim_type == 1) {
                mode = "verification";
            } else if (sim_type == 2) {
                mode = "performance";
            } else {
                std::cerr << "Choose 1 or 2!\n";
                return EXIT_FAILURE;
            }
        }
        if (mode != "verification" && mode != "performance" && mode != "--reference") {
            std::cerr << "usage: test-batchCXX [verification | performance | --reference [case...]]\n";
            return 2;
        }
        bool reference = (mode == "--reference");
        bool performance = (mode == "performance");
        int nsteps = performance ? calls : nstepsVerification;
        double rtol = performance ? rtolPerf : rtolTight;
        double atol = performance ? atolPerf : atolTight;
        std::vector<std::string> only(args.begin() + (args.empty() ? 0 : 1), args.end());

        std::cout << "Running with nstep = " << nsteps << "\n";

        std::vector<BatchCase> cases = readCases("cases.txt");
        std::ostringstream summary;
        for (const auto& name : only) {
            bool found = false;
            for (const auto& c : cases) {
                found = found || c.name == name;
            }
            if (!found) {
                throw std::runtime_error("case " + name + " is not in cases.txt");
            }
        }

        for (const auto& c : cases) {
            if (!only.empty() && std::find(only.begin(), only.end(), c.name) == only.end()) {
                continue;
            }
            if (mechanismDir(c.name).empty()) {
                std::cout << "[SKIP] case " << c.name << ": not in database/ nor in " FLINT_EXTERNAL_DIR "/\n";
                continue;
            }
            double elapsed = 0;
            auto sol = newSolution(mechanismDir(c.name) + c.yaml);
            std::ostringstream species;
            if (mode == "verification") {
                species << "# time[s]";
                for (const auto& name : sol->thermo()->speciesNames()) {
                    species << " " << name;
                }
                species << "\n" << std::scientific << std::setprecision(8);
            }
            auto timeTemp = runCase(c, sol, nsteps, rtol, atol, elapsed, performance,
                                    mode == "verification" ? &species : nullptr);
            if (performance) {
                // as test-batchF: nbatch batches of passes over nT0 initial temperatures, each of at least tbatch s;
                // the time of a batch is the mean of its runs
                const int nbatch = 5, nT0 = 21;
                const double spreadT0 = 0.04;
                const double tbatch = 0.05;
                double Tmean = 0;              // of the final temperatures of a pass
                auto pass = [&]() {
                    double sum = 0;
                    Tmean = 0;
                    for (int k = 0; k < nT0; k++) {
                        BatchCase cT = c;
                        cT.T = c.T * (1 + spreadT0 * k / (nT0 - 1));
                        Tmean += runCase(cT, sol, nsteps, rtol, atol, elapsed, true).back().second / nT0;
                        sum += elapsed;
                    }
                    return sum;
                };
                int nrun = std::max(1, int(std::ceil(tbatch / std::max(pass(), 1e-6))));
                std::vector<double> times;
                for (int b = 0; b < nbatch; b++) {
                    double sum = 0;
                    for (int i = 0; i < nrun; i++) {
                        sum += pass();
                    }
                    times.push_back(sum / (nrun * nT0));
                }
                std::sort(times.begin(), times.end());
                elapsed = times[0];
                summary << c.name << "\t" << std::scientific << times[0] << "\t" << times[nbatch / 2] << "\t"
                        << std::fixed << std::setprecision(4) << timeTemp.back().second << "\t" << Tmean
                        << std::setprecision(6) << "\n";
            }
            std::cout << c.name << " Cantera-CXX time = " << std::scientific << elapsed << std::endl;
            if (performance) {
                continue;
            }

            std::string file;
            if (reference) {
                std::filesystem::create_directories("reference");
                file = "reference/" + c.name + ".dat";
            } else {
                std::filesystem::create_directories(c.name);
                file = c.name + "/batch-CXX.dat";
                std::ofstream(c.name + "/species-CXX.dat") << species.str();
            }
            std::ofstream out(file);
            if (reference) {
                out << "# test-batchF check reference: " << c.name << ", test-batchCXX --reference, Cantera "
                    << CANTERA_VERSION << "\n"
                    << "# database/" << c.name << "/" << c.yaml << ", IdealGasReactor, rtol " << rtol
                    << ", atol " << atol << "\n"
                    << "# T0 = " << c.T << " K, p0 = " << c.p << " Pa, Y = " << c.composition << "\n"
                    << "# time [s]  T [K]\n";
            }
            out << std::setprecision(17);
            for (const auto& [time, temp] : timeTemp) {
                out << time << "\t" << temp << "\n";
            }
            if (reference) {
                std::cout << "  wrote " << file << std::endl;
            }
        }

        if (performance) {
            std::ofstream("comp-batch-cantera.dat") << summary.str();
        }

        appdelete();
        return 0;

    } catch (std::exception& err) {
        std::cout << err.what() << std::endl;
        appdelete();
        return -1;
    }
}
