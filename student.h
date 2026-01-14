#pragma once
#include "Util.h"
#include <algorithm>
#include <numeric>
#include "fisher.h"

// ================= КРИТЕРИЙ СТЬЮДЕНТА =================
inline bool student_test(const vector<double>& sample1, const vector<double>& sample2,
    double alpha = 0.05, bool verbose = true) {

    int n1 = sample1.size();
    int n2 = sample2.size();

    if (n1 < 2 || n2 < 2) {
        cerr << "Ошибка: каждая выборка должна содержать не менее 2 наблюдений." << endl;
        return -1;
    }

    // 1. Вычисляем выборочные характеристики (формулы 2.28 и 2.29)
    double sum1 = accumulate(sample1.begin(), sample1.end(), 0.0);
    double sum2 = accumulate(sample2.begin(), sample2.end(), 0.0);

    double mean1 = sum1 / n1;
    double mean2 = sum2 / n2;

    double sum_sq1 = inner_product(sample1.begin(), sample1.end(), sample1.begin(), 0.0);
    double sum_sq2 = inner_product(sample2.begin(), sample2.end(), sample2.begin(), 0.0);

    // Несмещённые оценки дисперсий (формула 2.29)
    double s1_squared = (sum_sq1 - n1 * mean1 * mean1) / (n1 - 1);
    double s2_squared = (sum_sq2 - n2 * mean2 * mean2) / (n2 - 1);

    double s1 = sqrt(s1_squared);
    double s2 = sqrt(s2_squared);

    // 2. Проверяем равенство дисперсий с помощью критерия Фишера

    bool variances_equal = fisher_test(sample1, sample2, alpha);

    // 3. Вычисляем статистику t по соответствующей формуле
    double t;
    double f; // степени свободы

    if (variances_equal) {
        // ТОЧНЫЙ критерий Стьюдента (дисперсии равны) - формулы 3.5 и 3.6
        double s_squared = ((n1 - 1) * s1_squared + (n2 - 1) * s2_squared) / (n1 + n2 - 2);
        double s = sqrt(s_squared);

        t = (mean1 - mean2) / (s * sqrt(1.0 / n1 + 1.0 / n2));
        f = n1 + n2 - 2;

        if (verbose) {
            cout << "Используется ТОЧНЫЙ критерий Стьюдента (дисперсии равны)" << endl;
            cout << "Объединенная дисперсия s^2 = " << s_squared << endl;
        }
    }
    else {
        // ПРИБЛИЖЕННЫЙ критерий Стьюдента (дисперсии не равны) - формулы 3.7, 3.8, 3.9
        t = (mean1 - mean2) / sqrt((s1_squared / n1) + (s2_squared / n2));

        // Вычисление степеней свободы по формуле Уэлча-Саттертуэйта
        double w1 = s1_squared / n1;
        double w2 = s2_squared / n2;

        f = pow(w1 + w2, 2) / (pow(w1, 2) / (n1 - 1) + pow(w2, 2) / (n2 - 1));

        if (verbose) {
            cout << "Используется ПРИБЛИЖЕННЫЙ критерий Стьюдента (дисперсии не равны)" << endl;
            cout << "Степени свободы (по Уэлчу): f = " << f << endl;
        }
    }

    // 4. Критическое значение t-распределения (двусторонний критерий)
    double t_critical = t_ppf(alpha / 2, f);

    // 5. Формируем результат
    string result;
    result += "КРИТЕРИЙ СТЬЮДЕНТА сравнения средних двух выборок\n";

    result += "Параметры выборок:\n";
    result += "        n       x̄ (среднее)       s (ст. откл.)       s^2 (дисперсия)\n";
    result += "1:     " + to_string(n1) + "   " + to_string(mean1) + "   " + to_string(s1) + "   " + to_string(s1_squared) + "\n";
    result += "2:     " + to_string(n2) + "   " + to_string(mean2) + "   " + to_string(s2) + "   " + to_string(s2_squared) + "\n\n";

    // Проверка равенства дисперсий
    result += "ПРЕДВАРИТЕЛЬНАЯ ПРОВЕРКА (критерий Фишера):\n";
    result += "дисперсии " + string(variances_equal ? "РАВНЫ" : "НЕ РАВНЫ") + "\n\n";

    // Результаты критерия Стьюдента
    result += "РЕЗУЛЬТАТ КРИТЕРИЯ СТЬЮДЕНТА:\n";
    result += "t = " + to_string(t) + "\n";
    result += "f = " + to_string(f) + " (степени свободы)\n";
    result += "t_crit(" + to_string(f) + ") = " + to_string(t_critical) + " (для alpha/2, двусторонний критерий)\n\n";


    result += "РЕЗУЛЬТАТ:\n";
    if (fabs(t) <= t_critical) {
        result += "|t| = " + to_string(fabs(t)) + " ≤ t_crit = " + to_string(t_critical);
        result += "\n⇒ ПРИНИМАЕМ H₀: средние генеральных совокупностей РАВНЫ\n";
        result += "  (статистически значимых различий в средних не обнаружено)\n";
    }
    else {
        result += "|t| = " + to_string(fabs(t)) + " > t_crit = " + to_string(t_critical);
        result += "\n⇒ ОТВЕРГАЕМ H₀: средние генеральных совокупностей НЕ РАВНЫ\n";
        result += "  (обнаружены статистически значимые различия в средних)\n";
    }

    // 6. Вывод результатов
    if (verbose) {
        cout << result;
    }
    return (fabs(t) <= t_critical);
}





inline void run_student_test(const string& input_filename = "student.inp",
    const string& output_filename = "student.out",
    double alpha = 0.05) {

    // Чтение данных из файла
    ifstream infile(input_filename);
    if (!infile.is_open()) {
        cerr << "Ошибка: не удалось открыть файл " << input_filename << endl;
        return;
    }

    vector<double> sample1, sample2;
    string line;

    // Читаем первую выборку
    if (getline(infile, line)) {
        stringstream ss(line);
        double value;
        while (ss >> value) {
            sample1.push_back(value);
        }
    }

    // Читаем вторую выборку
    if (getline(infile, line)) {
        stringstream ss(line);
        double value;
        while (ss >> value) {
            sample2.push_back(value);
        }
    }

    infile.close();

    if (sample1.empty() || sample2.empty()) {
        cerr << "Ошибка: файл должен содержать две выборки данных" << endl;
        return;
    }

    cout << "Прочитано из файла " << input_filename << ":" << endl;
    cout << "Выборка 1: " << sample1.size() << " элементов" << endl;
    cout << "Выборка 2: " << sample2.size() << " элементов" << endl;

    // Выполняем критерий Стьюдента
    bool result = student_test(sample1, sample2, alpha, true);

    // Записываем результаты в файл
    ofstream outfile(output_filename);
    if (outfile.is_open()) {
        outfile << "РЕЗУЛЬТАТЫ КРИТЕРИЯ СТЬЮДЕНТА" << endl;
        outfile << "==============================" << endl;
        outfile << "Файл входных данных: " << input_filename << endl;
        outfile << "Уровень значимости alpha = " << alpha << endl << endl;

        outfile << "Выборка 1 (n=" << sample1.size() << "): ";
        for (size_t i = 0; i < sample1.size(); i++) {
            outfile << sample1[i];
            if (i < sample1.size() - 1) outfile << ", ";
        }
        outfile << endl;

        outfile << "Выборка 2 (n=" << sample2.size() << "): ";
        for (size_t i = 0; i < sample2.size(); i++) {
            outfile << sample2[i];
            if (i < sample2.size() - 1) outfile << ", ";
        }
        outfile << endl << endl;

        // Здесь можно добавить дополнительные результаты
        outfile << "Результат: " << (result ? "ПРИНИМАЕМ H₀" : "ОТВЕРГАЕМ H₀") << endl;

        outfile.close();
        cout << "Результаты сохранены в файл: " << output_filename << endl;
    }
}