#include "tau_study.h"

#include <iomanip>
#include <iostream>
#include <string>

#include "iteration.h"

using namespace std;

namespace {

// Дополняет строку пробелами до width символов (UTF-8: кириллица — 2 байта на символ).
string pad(const string& text, size_t width) {
    size_t symbols = 0;
    for (unsigned char c : text) {
        if ((c & 0xC0) != 0x80) {
            ++symbols;
        }
    }
    return symbols >= width ? text : text + string(width - symbols, ' ');
}

// То же, но пробелы слева (для заголовков числовых столбцов).
string padLeft(const string& text, size_t width) {
    size_t symbols = 0;
    for (unsigned char c : text) {
        if ((c & 0xC0) != 0x80) {
            ++symbols;
        }
    }
    return symbols >= width ? text : string(width - symbols, ' ') + text;
}

string statusOf(const IterationResult& result) {
    if (result.converged) {
        return "сошёлся";
    }
    if (result.diverged) {
        return "расходится";
    }
    return "не успел";
}

}  // namespace

void studyTau(const LinearSystem& system, double eps, int maxIter) {
    const optional<IterationResult> optimal = solveOptimal(system.A, system.b, eps, maxIter);
    if (!optimal) {
        cout << "Матрица не симметрична или не положительно определена.\n";
        return;
    }

    const EigenBounds& bounds = optimal->bounds;
    const double tauOpt = optimal->tau;
    const double tauLimit = 2.0 / bounds.max;

    cout << "λ_min ≈ " << bounds.min << ", λ_max ≈ " << bounds.max << '\n'
         << "τ_opt = " << tauOpt << ", граница сходимости 2/λ_max = " << tauLimit << "\n\n";

    struct Case {
        string label;
        double tau;
    };
    const vector<Case> cases = {
        {"0.25·τ_opt", 0.25 * tauOpt},
        {"0.5·τ_opt", 0.5 * tauOpt},
        {"0.75·τ_opt", 0.75 * tauOpt},
        {"0.9·τ_opt", 0.9 * tauOpt},
        {"τ_opt", tauOpt},
        {"1.1·τ_opt", 1.1 * tauOpt},
        {"1.25·τ_opt", 1.25 * tauOpt},
        {"0.99·2/λ_max", 0.99 * tauLimit},
        {"1.01·2/λ_max", 1.01 * tauLimit},
    };

    cout << pad("τ", 14) << padLeft("значение", 12) << "  " << padLeft("итераций", 10) << "  "
         << padLeft("‖r‖/‖b‖", 12) << "  " << "результат\n";
    for (const Case& c : cases) {
        const IterationResult result = simpleIteration(system.A, system.b, c.tau, eps, maxIter);
        cout << pad(c.label, 14) << setw(12) << setprecision(6) << c.tau << "  "
             << setw(10) << result.iterations << "  "
             << setw(12) << setprecision(3) << result.relativeResidual << "  "
             << statusOf(result) << '\n';
    }
    cout << "\nНаименьшее число итераций — при τ = τ_opt; при τ ≥ 2/λ_max метод расходится.\n";
}

void studyConditioning(double eps, int maxIter) {
    struct Case {
        string name;
        LinearSystem system;
    };
    vector<Case> cases;
    for (size_t n : {2, 3, 4, 5}) {
        cases.push_back({"Гильберта", generateByFormula(n)});
    }
    for (size_t n : {10, 50, 100}) {
        cases.push_back({"случайная", generateRandom(n, 1)});
    }

    cout << pad("матрица", 11) << padLeft("n", 4) << "  " << padLeft("κ", 11) << "  "
         << padLeft("ρ", 11) << "  " << padLeft("k_теор", 9) << "  "
         << padLeft("k_факт", 9) << "  " << "результат\n";
    for (const Case& c : cases) {
        const optional<IterationResult> result = solveOptimal(c.system.A, c.system.b, eps, maxIter);
        cout << pad(c.name, 11) << setw(4) << c.system.A.size() << "  ";
        if (!result) {
            cout << "матрица не СПД\n";
            continue;
        }
        const double kappa = result->bounds.max / result->bounds.min;
        cout << setw(11) << setprecision(4) << kappa << "  "
             << setw(11) << setprecision(8) << result->rho << "  "
             << setw(9) << result->theoreticalIterations << "  "
             << setw(9) << result->iterations << "  "
             << statusOf(*result) << '\n';
    }
    cout << "\nЧем больше κ, тем ближе ρ к 1 и тем больше итераций нужно.\n";
}
