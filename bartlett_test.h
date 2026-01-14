#pragma once
#include "customBoost.h"
#include <vector>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <iomanip>
#include <sstream>

 //================= КРИТЕРИЙ БАРТЛЕТТА =================
 //Проверка однородности дисперсий k выборок (k ≥ 2)
inline bool bartlett_test(const std::vector<std::vector<double>>& samples,
    double alpha = 0.05, bool verbose = true) {
    bool test_result = false;

    int m = samples.size(); // количество выборок

    // 1. Проверка размеров выборок и вычисление исправленных дисперсий
    std::vector<int> n(m);        // объемы выборок
    std::vector<double> s2(m);    // исправленные выборочные дисперсии
    std::vector<double> s(m);     // стандартные отклонения

    for (int i = 0; i < m; ++i) {
        n[i] = samples[i].size();

        // Вычисляем среднее
        double sum = std::accumulate(samples[i].begin(), samples[i].end(), 0.0);
        double mean = sum / n[i];

        double sum_sq = 0.0;
        for (size_t j = 0; j < samples[i].size(); ++j) {
            sum_sq += samples[i][j] * samples[i][j];
        }

        s2[i] = (sum_sq - n[i] * mean * mean) / (n[i] - 1);
        s[i] = std::sqrt(s2[i]);
    }

    int N = std::accumulate(n.begin(), n.end(), 0); // общий объем
    int total_df = N - m;                           // сумма степеней свободы

    double weighted_variance_num = 0.0; // числитель
    for (int i = 0; i < m; ++i) {
        weighted_variance_num += (n[i] - 1) * s2[i];
    }
    double s2_pooled = weighted_variance_num / total_df;

    double chi_numenator = total_df * std::log(s2_pooled);
    for (int i = 0; i < m; ++i) {
        chi_numenator -= (n[i] - 1) * std::log(s2[i]);
    }

    double C = 1.0;
    double sum_inverse = 0.0;

    for (int i = 0; i < m; ++i) {
        sum_inverse += 1.0 / (n[i] - 1);
    }

    C = 1.0 + (1.0 / (3.0 * (m - 1))) * (sum_inverse - 1.0 / total_df);

    double chi2_calculated = chi_numenator / C;

    int df = m - 1; // степени свободы для χ²
    double chi2_critical = chi_ppf(1-alpha, df);  // Исправлено: chi_ppf вместо chi2_ppf

    //Формирование результатов
    std::ostringstream result;
    result << std::fixed << std::setprecision(6);

    result << "КРИТЕРИЙ БАРТЛЕТТА\n";

    // Вывод промежуточных вычислений
    result << "ПРОМЕЖУТОЧНЫЕ ВЫЧИСЛЕНИЯ:\n";
    result << "1. Общая сумма степеней свободы: SUM(n_i - 1) = " << total_df << "\n";
    result << "2. Числитель взвешенной дисперсии: SUM[(n_i-1)*s_i^2] = "
        << weighted_variance_num << "\n";
    result << "3. Объединенная дисперсия: s^2_общ = " << s2_pooled << "\n";
    result << "4. ln(s^2_общ) = " << std::log(s2_pooled) << "\n\n";

    result << "chi_numenator = " << chi_numenator << "\n\n";

    result << "ФОРМУЛА 4.4 (поправочный коэффициент C):\n";
    result << "C = 1 + [1 / (3*(k-1))] * [SUM(1/(n_i-1)) - 1/SUM(n_i-1)]\n";
    result << "C = " << C << "\n\n";

    result << "ФОРМУЛА 4.5 (исправленная статистика chi^2):\n";
    result << "chi^2 = chi_numenator / C = " << chi_numenator << " / "
        << C << " = " << chi2_calculated << "\n\n";

    result << "КРИТИЧЕСКОЕ ЗНАЧЕНИЕ:\n";
    result << "chi^2_crit(" << df << ") = "
        << chi2_critical << " (для alpha = "
        << alpha << ")\n\n";

    result << "РЕШЕНИЕ:\n";
    if (chi2_calculated <= chi2_critical) {
        result << "chi^2 = " << chi2_calculated
            << " <= chi^2_crit = " << chi2_critical;
        result << "\n=> ПРИНИМАЕМ H0: дисперсии ОДНОРОДНЫ (равны)\n";
        test_result = true;
    }
    else {
        result << "chi^2 = " << chi2_calculated
            << " > chi^2_crit = " << chi2_critical;
        result << "\n=> ОТВЕРГАЕМ H0: дисперсии НЕОДНОРОДНЫ (не все равны)\n";
    }

    // 9. Вывод результатов
    if (verbose) {
        std::cout << result.str();
    }
    return test_result;
}



#include <fstream>
#include <random>
#include <string>
inline std::vector<std::vector<double>> read_samples_from_file(const std::string& filename) {
    std::vector<std::vector<double>> samples;
    std::ifstream file(filename);

    if (!file.is_open()) {
        std::cerr << "Ошибка: не удалось открыть файл " << filename << std::endl;
        return samples;
    }

    std::string line;
    int line_num = 0;

    while (std::getline(file, line)) {
        line_num++;
        if (line.empty() || line[0] == '#') {
            continue; // Пропускаем пустые строки и комментарии
        }

        std::vector<double> sample;
        std::istringstream iss(line);
        double value;

        while (iss >> value) {
            sample.push_back(value);
        }

        if (!sample.empty()) {
            samples.push_back(sample);
            std::cout << "Прочитана выборка " << line_num << ": " << sample.size()
                << " элементов" << std::endl;
        }
    }

    file.close();
    std::cout << "Всего прочитано " << samples.size() << " выборок" << std::endl;
    return samples;
}

// Функция для записи результатов критерия Бартлетта в файл
inline void bartlett_test_to_file(const std::vector<std::vector<double>>& samples,
    const std::string& output_filename,
    double alpha = 0.05) {

    // Временный поток для сбора результатов
    std::ostringstream result_stream;
    result_stream << std::fixed << std::setprecision(6);

    // Сохраняем оригинальный буфер cout
    auto old_cout_buffer = std::cout.rdbuf();

    // Перенаправляем вывод в строковый поток
    std::cout.rdbuf(result_stream.rdbuf());

    // Выполняем критерий Бартлетта с выводом
    bartlett_test(samples, alpha, true);

    // Восстанавливаем оригинальный буфер cout
    std::cout.rdbuf(old_cout_buffer);

    // Записываем результаты в файл
    std::ofstream out_file(output_filename);
    if (out_file.is_open()) {
        out_file << result_stream.str();
        std::cout << "Результаты записаны в файл: " << output_filename << std::endl;
    }
    else {
        std::cerr << "Ошибка: не удалось создать файл " << output_filename << std::endl;
    }
}

// Функция для выполнения полного теста из файла
inline void run_bartlett(const std::string& input_filename = "bartlett_test.inp",
    const std::string& output_filename = "bartlett_test.out",
    double alpha = 0.05) {

    auto samples = read_samples_from_file(input_filename);
    bartlett_test_to_file(samples, output_filename, alpha);
}