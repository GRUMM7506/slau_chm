#ifdef _WIN32
#define NOMINMAX
#define WIN32_LEAN_AND_MEAN
#include <windows.h>  // SetConsoleOutputCP: кириллица в консоли Windows
#endif

#include <cstdlib>
#include <iostream>
#include <limits>
#include <optional>
#include <random>
#include <string>

#include "iteration.h"
#include "linear_system.h"
#include "research.h"
#include "tau_study.h"

using namespace std;

namespace {

const double kEps = 1e-10;        // ‖r‖₂ / ‖b‖₂ < ε
const int kMaxIter = 10'000'000;  // защита от бесконечного счёта

void clearInput() {
    cin.clear();
    cin.ignore(numeric_limits<streamsize>::max(), '\n');
}

optional<long long> readNumber(const string& prompt) {
    cout << prompt;
    long long value = 0;
    if (!(cin >> value)) {
        if (cin.eof()) {
            exit(0);  // ввод закончился (например, команды пришли через pipe)
        }
        clearInput();
        return nullopt;
    }
    return value;
}

optional<size_t> readSize() {
    const optional<long long> n = readNumber("Введите размерность n: ");
    if (!n || *n <= 0) {
        cout << "Размерность должна быть целым положительным числом.\n";
        return nullopt;
    }
    return static_cast<size_t>(*n);
}

void printMenu() {
    cout << "\n===== Метод простой итерации с оптимальным параметром =====\n"
         << "1. Ввод с клавиатуры\n"
         << "2. Чтение из файла\n"
         << "3. Случайная СПД-матрица\n"
         << "4. Матрица Гильберта (по формуле)\n"
         << "5. Задание 2: зависимость от τ (случайная матрица)\n"
         << "6. Задание 2: зависимость от обусловленности\n"
         << "7. Задание 3: автотесты\n"
         << "8. Сравнение указателей и индексации\n"
         << "0. Выход\n";
}

void printReport(const LinearSystem& system, const IterationResult& result) {
    const EigenBounds gershgorin = gershgorinBounds(system.A);

    cout << "\n----- Результат -----\n"
         << "λ_min ≈ " << result.bounds.min << ", λ_max ≈ " << result.bounds.max
         << (result.bounds.converged ? "" : " (степенной метод не сошёлся, оценка грубая)") << '\n'
         << "Оценка Гершгорина: [" << gershgorin.min << ", " << gershgorin.max << "]\n"
         << "κ = λ_max / λ_min ≈ " << result.bounds.max / result.bounds.min << '\n'
         << "τ_opt = " << result.tau << ", ρ = " << result.rho << '\n'
         << "Итераций: " << result.iterations
         << " (теоретическая оценка " << result.theoreticalIterations << ")\n";

    if (result.converged) {
        cout << "Метод сошёлся: ‖r‖₂ / ‖b‖₂ < " << kEps << '\n';
    } else if (result.diverged) {
        cout << "Метод разошёлся.\n";
    } else {
        cout << "Метод не сошёлся за " << kMaxIter << " итераций.\n";
    }

    cout << "\nx = ";
    printVector(result.x);

    const Vector r = residual(system.A, result.x, system.b);
    cout << "\nНевязка r = Ax − b:\n"
         << "  ‖r‖₂ = " << euclideanNorm(r) << '\n'
         << "  ‖r‖₁ = " << manhattanNorm(r) << '\n'
         << "  ‖r‖∞ = " << chebyshevNorm(r) << '\n'
         << "  E_avg = ‖r‖₁ / n = " << averageError(r) << '\n';

    if (system.exactSolution) {
        const Vector e = errorVector(*system.exactSolution, result.x);
        cout << "\nОшибка e = x_exact − x:\ne = ";
        printVector(e);
        cout << "  ‖e‖∞ = " << chebyshevNorm(e) << '\n';
    }
}

void solveAndReport(const LinearSystem& system) {
    printSystem(system);

    optional<IterationResult> result;
    const double seconds = measureSeconds([&] {
        result = solveOptimal(system.A, system.b, kEps, kMaxIter);
    });

    if (!result) {
        cout << "Матрица не симметрична или не положительно определена — метод неприменим.\n";
        return;
    }
    printReport(system, *result);
    cout << "\nВремя решения: " << seconds << " с\n";
}

}  // namespace

int main() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
#endif

    while (true) {
        printMenu();
        const optional<long long> choice = readNumber("Выбор: ");
        if (!choice) {
            cout << "Введите номер пункта меню.\n";
            continue;
        }

        switch (*choice) {
            case 0:
                return 0;
            case 1:
                if (const auto system = readFromConsole()) {
                    solveAndReport(*system);
                } else {
                    clearInput();
                }
                break;
            case 2: {
                cout << "Путь к файлу: ";
                string path;
                cin >> path;
                if (const auto system = readFromFile(path)) {
                    solveAndReport(*system);
                }
                break;
            }
            case 3:
                if (const auto n = readSize()) {
                    solveAndReport(generateRandom(*n, random_device{}()));
                }
                break;
            case 4:
                if (const auto n = readSize()) {
                    solveAndReport(generateByFormula(*n));
                }
                break;
            case 5:
                if (const auto n = readSize()) {
                    studyTau(generateRandom(*n, random_device{}()), kEps, kMaxIter);
                }
                break;
            case 6:
                studyConditioning(kEps, kMaxIter);
                break;
            case 7:
                runAutoTests(kEps, kMaxIter);
                break;
            case 8:
                if (const auto n = readSize()) {
                    comparePointerAndIndex(*n, 200);
                }
                break;
            default:
                cout << "Нет такого пункта.\n";
        }
    }
}
