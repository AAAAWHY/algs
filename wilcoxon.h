#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <iostream>
#include <string>
#include <map>
#include <iomanip>
#include "Util.h"
const double M_PI = 3.14159265358979323846;
using namespace std;


struct WilcoxonResult {
    double T_statistic;     
    double T_expected;     
    double T_variance;      
    double p_value;         
    double critical_value;  
    int n;                  
    bool reject_H0;         
};

// Таблица критических значений для двустороннего теста (α=0.05)
const map<int, double> CRITICAL_VALUES = {
    {5, 0}, {6, 2}, {7, 3}, {8, 5}, {9, 8}, {10, 10},
    {11, 13}, {12, 17}, {13, 21}, {14, 25}, {15, 30},
    {16, 35}, {17, 41}, {18, 47}, {19, 53}, {20, 60},
    {21, 67}, {22, 75}, {23, 83}, {24, 91}, {25, 100}
};

inline vector<double> assign_ranks(const vector<double>& values) {
    int n = values.size();
    vector<pair<double, int>> indexed(n);

    for (int i = 0; i < n; i++) {
        indexed[i] = make_pair(values[i], i);
    }

    sort(indexed.begin(), indexed.end());

    vector<double> ranks(n);
    int i = 0;
    while (i < n) {
        int j = i;
        while (j < n && indexed[j].first == indexed[i].first) j++;

        double avg_rank = (i + j - 1) / 2.0 + 1.0;

        for (int k = i; k < j; k++) {
            ranks[indexed[k].second] = avg_rank;
        }

        i = j;
    }

    return ranks;
}

// Точное распределение для малых n (до 15)
inline vector<vector<double>> get_exact_distribution(int n) {
    vector<vector<double>> dist;

    if (n <= 15) {
        dist.resize(n + 1, vector<double>(n * (n + 1) / 2 + 1, 0.0));
        for (int i = 0; i <= n * (n + 1) / 2; i++) {
            dist[0][i] = 0.0;
        }
    }

    return dist;
}

// Основная функция критерия Уилкоксона
inline WilcoxonResult wilcoxon_test(const vector<double>& x, const vector<double>& y, double alpha = 0.05) {
    WilcoxonResult result;

    int N = x.size();

    vector<double> diffs(N);
    vector<double> abs_diffs;
    vector<double> signs;

    for (int i = 0; i < N; i++) {
        diffs[i] = x[i] - y[i];
        if (fabs(diffs[i]) > 1e-10) { 
            abs_diffs.push_back(fabs(diffs[i]));
            signs.push_back(diffs[i] > 0 ? 1.0 : -1.0);
        }
    }

    result.n = abs_diffs.size();

    if (result.n < 5) {
        cerr << "Warning: too few non-zero differences" << endl;
        return result;
    }

    vector<double> ranks = assign_ranks(abs_diffs);

    double T_plus = 0.0, T_minus = 0.0;
    for (int i = 0; i < result.n; i++) {
        if (signs[i] > 0) {
            T_plus += ranks[i];
        }
        else {
            T_minus += ranks[i];
        }
    }

    result.T_statistic = min(T_plus, T_minus);

    result.T_expected = result.n * (result.n + 1.0) / 4.0;
    result.T_variance = result.n * (result.n + 1.0) * (2.0 * result.n + 1.0) / 24.0;

    map<double, int> ties;
    for (double r : ranks) ties[r]++;

    double tie_correction = 0.0;
    for (const auto& t : ties) {
        if (t.second > 1) {
            tie_correction += (pow(t.second, 3) - t.second);
        }
    }

    if (tie_correction > 0) {
        result.T_variance -= tie_correction / 48.0;
    }

    if (result.n <= 25) {
        auto it = CRITICAL_VALUES.find(result.n);
        if (it != CRITICAL_VALUES.end()) {
            result.critical_value = it->second;
        }
        else {
            result.critical_value = 60 + (result.n - 20) * 7;
        }

        result.reject_H0 = (result.T_statistic <= result.critical_value);

        if (result.T_variance > 0) {
            double z = fabs((result.T_statistic - result.T_expected) / sqrt(result.T_variance));
            result.p_value = 2.0 * (1.0 - 0.5 * (1.0 + erf(z / sqrt(2.0))));
        }
    }
    else {
        double n1 = result.n;

        double T1 = (result.T_statistic - (n1 * (n1 + 1.0) / 4.0)) /
            sqrt(n1 * (n1 + 1.0) * (2.0 * n1 + 1.0) / 24.0);

        double T1_prime;
        if (n1 - T1 * T1 != 0) {
            T1_prime = (T1 / 2.0) * (1.0 + sqrt((n1 - 1.0) / (n1 - T1 * T1)));
        }
        else {
            T1_prime = T1; 
        }

        double t_quantile, z_quantile;

        try {
            boost::math::students_t dist_student(n1 - 1);
            t_quantile = boost::math::quantile(dist_student, 1.0 - alpha / 2.0);
        }
        catch (...) {
            t_quantile = boost::math::quantile(boost::math::normal_distribution<>(), 1.0 - alpha / 2.0);
        }

        z_quantile = boost::math::quantile(boost::math::normal_distribution<>(), 1.0 - alpha / 2.0);

        double T_star = 0.5 * (t_quantile + z_quantile);

        double T_star_lower = -T_star;
        double T_star_upper = T_star;

        result.reject_H0 = (T1_prime <= T_star_lower) || (T1_prime >= T_star_upper);

        result.p_value = 2.0 * (1.0 - boost::math::cdf(boost::math::normal_distribution<>(), fabs(T1_prime)));

        result.critical_value = result.T_expected - T_star * sqrt(result.T_variance);
    }
    return result;
}
// Чтение парных данных из файла
inline bool read_paired_data(const string& filename, vector<double>& x, vector<double>& y) {
    ifstream file(filename);
    if (!file.is_open()) return false;

    x.clear();
    y.clear();
    double x_val, y_val;

    while (file >> x_val >> y_val) {
        x.push_back(x_val);
        y.push_back(y_val);
    }

    file.close();
    return !x.empty();
}

// Запись результатов в файл
inline void write_results(const string& filename, const vector<double>& x, const vector<double>& y,
    const WilcoxonResult& result, double alpha) {
    ofstream file(filename);

    file << "WILCOXON SIGNED-RANK TEST\n";
    file << "==========================\n\n";

    file << "Sample size: " << x.size() << " pairs\n";
    file << "Non-zero differences: " << result.n << "\n\n";

    file << "Data:\n";
    file << "No.      X        Y      Diff    |Diff|    Rank\n";
    file << "-----------------------------------------------\n";

    // Для ранжирования нужны все абсолютные значения
    vector<double> all_abs_diffs;
    for (size_t i = 0; i < x.size(); i++) {
        double diff = x[i] - y[i];
        if (fabs(diff) > 1e-10) {
            all_abs_diffs.push_back(fabs(diff));
        }
    }

    vector<double> all_ranks = assign_ranks(all_abs_diffs);

    int rank_idx = 0;
    for (size_t i = 0; i < x.size(); i++) {
        double diff = x[i] - y[i];
        double abs_diff = fabs(diff);
        double rank = 0;

        if (fabs(diff) > 1e-10) {
            rank = all_ranks[rank_idx++];
        }

        file << fixed << setprecision(3);
        file << setw(3) << (i + 1) << "  ";
        file << setw(8) << x[i] << "  ";
        file << setw(8) << y[i] << "  ";
        file << setw(8) << diff << "  ";
        file << setw(8) << abs_diff << "  ";
        file << setw(8) << rank << "\n";
    }

    file << "\nResults:\n";
    file << "  T statistic = " << result.T_statistic << "\n";
    file << "  Expected T = " << result.T_expected << "\n";
    file << "  Variance = " << result.T_variance << "\n";
    file << "  Critical value (α=" << alpha << ") = " << result.critical_value << "\n";
    file << "  p-value = " << result.p_value << "\n\n";

    file << "Hypothesis test:\n";
    file << "  H0: Median difference = 0\n";
    file << "  H1: Median difference ≠ 0\n\n";

    file << "Conclusion: ";
    if (result.reject_H0) {
        file << "REJECT H0 (significant difference)\n";
    }
    else {
        file << "FAIL TO REJECT H0 (no significant difference)\n";
    }

    file.close();
}

// Основная функция для использования из программы
inline void run_wilcoxon_from_file(const string& input_file, const string& output_file, double alpha = 0.05) {
    vector<double> x, y;

    if (!read_paired_data(input_file, x, y)) {
        cerr << "Error reading file: " << input_file << endl;
        return;
    }

    cout << "Read " << x.size() << " pairs from " << input_file << endl;

    WilcoxonResult result = wilcoxon_test(x, y, alpha);

    write_results(output_file, x, y, result, alpha);

    cout << "\nResults:\n";
    cout << "  T statistic = " << result.T_statistic << endl;
    cout << "  Critical value (α=" << alpha << ") = " << result.critical_value << endl;
    cout << "  p-value = " << result.p_value << endl;
    cout << "  Conclusion: " << (result.reject_H0 ? "REJECT H0" : "FAIL TO REJECT H0") << endl;
    cout << "  Output saved to " << output_file << endl;
}

// ================= ФУНКЦИЯ ДЛЯ РАБОТЫ С ФАЙЛАМИ =================
inline void run_wilcoxon(const string& input_filename = "wilcoxon.inp",
    const string& output_filename = "wilcoxon.out",
    double alpha = 0.05) {

    cout << "Критерий Уилкоксона" << endl;
    cout << "Файл входных данных: " << input_filename << endl;

    // Используем существующую функцию
    run_wilcoxon_from_file(input_filename, output_filename, alpha);

    cout << "Результаты сохранены в файл: " << output_filename << endl;
}