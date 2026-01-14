#pragma once
#include "Util.h"
#include <algorithm>
#include <vector>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <numeric>
#include <map>
#include <sstream>

using namespace std;

// ================= КРИТЕРИЙ КРАСКЕЛА-УОЛЛИСА =================

// Структура для возврата результатов теста
struct KruskalWallisResult {
    double H_statistic;       // Статистика H
    double H_corrected;       // Скорректированная статистика H1
    int df;                   // Степени свободы (k-1)
    double chi2_critical;     // Критическое значение χ²
    double F_critical;        // Критическое значение F
    double H_critical;        // Критическое значение Hα
    bool reject_H0;           // Отвергаем H0? (true = отвергаем)
    vector<double> sum_ranks; // Суммы рангов по выборкам
    vector<int> sample_sizes; // Объемы выборок
};

// Структура для хранения ранжированных данных
struct RankedValue {
    double value;     // Исходное значение
    int group;        // Номер группы (выборки)
    double rank;      // Присвоенный ранг
    int original_idx; // Оригинальный индекс в группе
};

// Функция для присвоения рангов с учетом связей (одинаковых значений)
inline vector<RankedValue> assign_ranks(const vector<vector<double>>& samples) {
    vector<RankedValue> all_values;
    int total_n = 0;

    // Собираем все значения с информацией о группе
    for (int group_idx = 0; group_idx < samples.size(); group_idx++) {
        for (int i = 0; i < samples[group_idx].size(); i++) {
            RankedValue rv;
            rv.value = samples[group_idx][i];
            rv.group = group_idx;
            rv.original_idx = i;
            all_values.push_back(rv);
            total_n++;
        }
    }

    // Сортируем по значению
    sort(all_values.begin(), all_values.end(),
        [](const RankedValue& a, const RankedValue& b) { return a.value < b.value; });

    // Присваиваем ранги с учетом связей
    int i = 0;
    while (i < total_n) {
        // Находим группу одинаковых значений
        int j = i;
        while (j < total_n && all_values[j].value == all_values[i].value) {
            j++;
        }

        // Количество одинаковых значений
        int tie_count = j - i;

        // Средний ранг для этой группы
        double avg_rank = (i + j - 1) / 2.0 + 1; // +1 потому что ранги начинаются с 1

        // Присваиваем средний ранг всем значениям в группе
        for (int k = i; k < j; k++) {
            all_values[k].rank = avg_rank;
        }

        i = j;
    }

    return all_values;
}

inline KruskalWallisResult kruskal_wallis_test(const vector<vector<double>>& samples, double alpha = 0.05) {
    KruskalWallisResult result;
    int k = samples.size(); // Количество выборок

    if (k < 2) {
        cerr << "Ошибка: должно быть не менее 2 выборок." << endl;
        return result;
    }

    // Вычисляем объемы выборок и общий объем
    result.sample_sizes.resize(k);
    int N = 0;
    for (int i = 0; i < k; i++) {
        result.sample_sizes[i] = samples[i].size();
        N += result.sample_sizes[i];
    }

    vector<RankedValue> ranked_values = assign_ranks(samples);

    result.sum_ranks.resize(k, 0.0);
    for (const auto& rv : ranked_values) {
        result.sum_ranks[rv.group] += rv.rank;
    }

    double H = 0.0;
    for (int i = 0; i < k; i++) {
        if (result.sample_sizes[i] > 0) {
            H += (result.sum_ranks[i] * result.sum_ranks[i]) / result.sample_sizes[i];
        }
    }

    H = (12.0 / (N * (N + 1.0))) * H - 3.0 * (N + 1.0);

    result.H_statistic = H;

    result.H_corrected = (H / 2.0) * (1.0 + (N - k) / (N - 1.0 - H));

    double F_quantile = 0.0;
    if (N > k) {
        F_quantile = f_ppf(1.0 - alpha, k - 1, N - k);
    }

    double chi2_quantile = chi_ppf(1.0 - alpha, k - 1);

    result.H_critical = 0.5 * ((k - 1) * F_quantile + chi2_quantile);
    result.chi2_critical = chi2_quantile;
    result.F_critical = F_quantile;

    result.reject_H0 = (result.H_corrected > result.H_critical) || (H > chi2_quantile);

    return result;
}

inline vector<vector<double>> read_samples_from_file_lines(const string& filename) {
    vector<vector<double>> samples;
    ifstream file(filename);

    if (!file.is_open()) {
        cerr << "Ошибка: не удалось открыть файл " << filename << endl;
        return samples;
    }

    string line;
    while (getline(file, line)) {
        if (line.empty()) continue;

        vector<double> sample;
        stringstream ss(line);
        double value;

        while (ss >> value) {
            sample.push_back(value);
        }

        if (!sample.empty()) {
            samples.push_back(sample);
        }
    }

    file.close();
    return samples;
}
inline void write_kruskal_wallis_results_to_file(const string& filename,
    const vector<vector<double>>& samples,
    const KruskalWallisResult& result,
    double alpha = 0.05) {
    ofstream file(filename);

    if (!file.is_open()) {
        cerr << "Ошибка: не удалось создать файл " << filename << endl;
        return;
    }

    int k = samples.size();
    int N = 0;
    for (const auto& sample : samples) {
        N += sample.size();
    }

    file << "=== РЕЗУЛЬТАТЫ КРИТЕРИЯ КРАСКЕЛА-УОЛЛИСА ===" << endl;

    file << "ПАРАМЕТРЫ ТЕСТА:" << endl;
    file << "  Уровень значимости α = " << alpha << endl;
    file << "  Количество выборок k = " << k << endl;
    file << "  Общий объем N = " << N << endl << endl;

    file << "ВЫБОРКИ:" << endl;
    for (int i = 0; i < k; i++) {
        file << "  Выборка " << (i + 1) << " (n=" << samples[i].size() << "): ";
        for (size_t j = 0; j < samples[i].size(); j++) {
            file << samples[i][j];
            if (j < samples[i].size() - 1) file << ", ";
        }
        file << endl;
    }
    file << endl;

    // Ранжирование и вывод рангов
    vector<RankedValue> ranked_values = assign_ranks(samples);
    file << "РАНЖИРОВАННЫЕ ДАННЫЕ:" << endl;
    file << "  Значение | Группа | Ранг" << endl;
    file << "  --------------------------" << endl;

    for (const auto& rv : ranked_values) {
        file << "  " << rv.value << " | " << (rv.group + 1) << " | " << rv.rank << endl;
    }
    file << endl;

    file << "СУММЫ РАНГОВ ПО ВЫБОРКАМ:" << endl;
    for (int i = 0; i < k; i++) {
        file << "  R_" << (i + 1) << " = " << result.sum_ranks[i]
            << " (n_" << (i + 1) << " = " << result.sample_sizes[i] << ")" << endl;
    }
    file << endl;

    file << "ВЫЧИСЛЕННЫЕ ЗНАЧЕНИЯ:" << endl;
    file << "  Статистика H = " << result.H_statistic << endl;
    file << "  Скорректированная H1 = " << result.H_corrected << endl;
    file << "  Степени свободы df = k-1 = " << result.df << endl;
    file << "  Критическое значение χ²_{" << (1 - alpha) << "}(" << result.df << ") = "
        << result.chi2_critical << endl;

    if (N > k) {
        file << "  Критическое значение F_{" << (1 - alpha) << "}(" << (k - 1) << "," << (N - k)
            << ") = " << result.F_critical << endl;
    }

    file << "  Критическое значение Hα = " << result.H_critical << endl;;

    file << "РЕЗУЛЬТАТ:" << endl;
    if (result.reject_H0) {
        file << "  H1 = " << result.H_corrected << " > Hα = " << result.H_critical;
        file << "\n  ⇒ ОТВЕРГАЕМ H₀: существуют статистически значимые различия между выборками" << endl;
        file << "    (не все выборки происходят из одной генеральной совокупности)" << endl;
    }
    else {
        file << "  H1 = " << result.H_corrected << " ≤ Hα = " << result.H_critical;
        file << "\n  ⇒ ПРИНИМАЕМ H₀: нет статистически значимых различий между выборками" << endl;
        file << "    (все выборки могут происходить из одной генеральной совокупности)" << endl;
    }

    file.close();
    cout << "Результаты критерия Краскела-Уоллиса сохранены в файл: " << filename << endl;
}

// Основная функция для использования из программы
inline void run_kruskal_wallis(const string& input_file = "kruskal_wallis", const string& output_file = "kruskal_wallis.out",
    double alpha = 0.05, bool use_line_format = false) {
    // Чтение выборок из файла
    vector<vector<double>> samples;

    if (use_line_format) {
        samples = read_samples_from_file_lines(input_file);
    }
    else {
        samples = read_samples_from_file_lines(input_file);
    }

    if (samples.empty()) {
        cerr << "Ошибка: не удалось прочитать данные из файла " << input_file << endl;
        return;
    }

    int total_n = 0;
    for (const auto& sample : samples) {
        total_n += sample.size();
    }

    cout << "Прочитано " << samples.size() << " выборок, всего " << total_n << " значений" << endl;

    // Проведение теста Краскела-Уоллиса
    KruskalWallisResult result = kruskal_wallis_test(samples, alpha);

    // Запись результатов в файл
    write_kruskal_wallis_results_to_file(output_file, samples, result, alpha);
}