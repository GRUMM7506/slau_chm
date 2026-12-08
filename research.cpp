#include "research.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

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

struct TestCase {
    string name;
    LinearSystem system;
};

struct TestRow {
    string name;
    size_t n = 0;
    optional<IterationResult> result;
    double residualNorm = 0.0;  // ‖Ax − b‖₂ по исходным A и b
    double errorNorm = 0.0;     // ‖x_exact − x‖∞
    double seconds = 0.0;
};

// Порог ошибки, при котором тест считается пройденным.
const double kErrorTolerance = 1e-6;

string statusOf(const TestRow& row) {
    if (!row.result) {
        return "матрица не СПД";
    }
    if (row.result->diverged) {
        return "расходится";
    }
    if (!row.result->converged) {
        return "не сошёлся за maxIter";
    }
    if (row.errorNorm > kErrorTolerance) {
        return "большая ошибка";
    }
    return "OK";
}

void printTable(const vector<TestRow>& rows) {
    cout << pad("матрица", 11) << padLeft("n", 4) << "  " << padLeft("κ", 10) << "  "
         << padLeft("τ_opt", 10) << "  " << padLeft("k_факт", 8) << "  "
         << padLeft("k_теор", 8) << "  " << padLeft("‖r‖₂", 9) << "  "
         << padLeft("‖e‖∞", 9) << "  " << padLeft("t, с", 9) << "  " << "статус\n";

    for (const TestRow& row : rows) {
        cout << pad(row.name, 11) << setw(4) << row.n << "  ";
        if (!row.result) {
            cout << statusOf(row) << '\n';
            continue;
        }
        const IterationResult& r = *row.result;
        cout << setw(10) << setprecision(4) << r.bounds.max / r.bounds.min << "  "
             << setw(10) << setprecision(4) << r.tau << "  "
             << setw(8) << r.iterations << "  "
             << setw(8) << r.theoreticalIterations << "  "
             << setw(9) << setprecision(2) << row.residualNorm << "  "
             << setw(9) << setprecision(2) << row.errorNorm << "  "
             << setw(9) << setprecision(3) << row.seconds << "  "
             << statusOf(row) << '\n';
    }
}

}  // namespace

void runAutoTests(double eps, int maxIter) {
    vector<TestCase> cases;
    for (size_t n : {10, 50, 100, 200, 300}) {
        cases.push_back({"случайная", generateRandom(n, static_cast<unsigned>(n))});
    }
    for (size_t n : {3, 4, 5, 6}) {
        cases.push_back({"Гильберта", generateByFormula(n)});
    }

    cout << "Автотесты: ε = " << eps << ", maxIter = " << maxIter
         << ", тест пройден, если метод сошёлся и ‖e‖∞ ≤ " << kErrorTolerance << "\n\n";

    vector<TestRow> rows;
    int passed = 0;
    for (const TestCase& c : cases) {
        TestRow row;
        row.name = c.name;
        row.n = c.system.A.size();
        row.seconds = measureSeconds([&] {
            row.result = solveOptimal(c.system.A, c.system.b, eps, maxIter);
        });
        if (row.result) {
            row.residualNorm = euclideanNorm(residual(c.system.A, row.result->x, c.system.b));
            row.errorNorm = chebyshevNorm(errorVector(*c.system.exactSolution, row.result->x));
        }
        if (statusOf(row) == "OK") {
            ++passed;
        }
        rows.push_back(row);
    }

    printTable(rows);
    cout << "\nПройдено " << passed << " из " << rows.size() << " тестов.\n";
}

void comparePointerAndIndex(size_t n, int repeats) {
    const LinearSystem system = generateRandom(n, 1);
    const Matrix& A = system.A;
    const Vector x(n, 1.0);
    Vector y(n);
    double checksum = 0.0;  // чтобы компилятор не выкинул вычисления

    const double indexSeconds = measureSeconds([&] {
        for (int repeat = 0; repeat < repeats; ++repeat) {
            for (size_t i = 0; i < n; ++i) {
                double sum = 0.0;
                for (size_t j = 0; j < n; ++j) {
                    sum += A(i, j) * x[j];
                }
                y[i] = sum;
            }
            checksum += y[repeat % n];
        }
    });

    const double pointerSeconds = measureSeconds([&] {
        for (int repeat = 0; repeat < repeats; ++repeat) {
            const double* row = A.data();
            for (size_t i = 0; i < n; ++i) {
                const double* element = row;
                const double* rowEnd = row + n;
                const double* xElement = x.data();
                double sum = 0.0;
                while (element != rowEnd) {
                    sum += *element++ * *xElement++;
                }
                y[i] = sum;
                row = rowEnd;
            }
            checksum += y[repeat % n];
        }
    });

    cout << "Умножение матрицы " << n << "×" << n << " на вектор, " << repeats << " раз:\n"
         << "  индексация A(i, j): " << setprecision(4) << indexSeconds << " с\n"
         << "  указатели:          " << setprecision(4) << pointerSeconds << " с\n"
         << "  отношение:          " << setprecision(3) << indexSeconds / pointerSeconds << "\n"
         << "  (контрольная сумма " << checksum << ")\n";
}
