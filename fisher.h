#pragma once
#include "Util.h"

// ================= КРИТЕРИЙ ФИШЕРА (F-критерий) =================
inline bool fisher_test(const vector<double>& sample1, const vector<double>& sample2,
    double alpha = 0.05, bool verbose = false) {

    int n1 = sample1.size();
    int n2 = sample2.size();

    double sum1 = 0.0, sum2 = 0.0;
    double sum_sq1 = 0.0, sum_sq2 = 0.0;

    for (double x : sample1) {
        sum1 += x;
        sum_sq1 += x * x;
    }
    for (double x : sample2) {
        sum2 += x;
        sum_sq2 += x * x;
    }

    double mean1 = sum1 / n1;
    double mean2 = sum2 / n2;

    double s1_squared = (sum_sq1 - n1 * mean1 * mean1) / (n1 - 1);  
    double s2_squared = (sum_sq2 - n2 * mean2 * mean2) / (n2 - 1);

    double F_calculated;
    int f1, f2;  

    if (s1_squared >= s2_squared) {
        F_calculated = s1_squared / s2_squared;  
        f1 = n1 - 1;  
        f2 = n2 - 1;  
    }
    else {
        F_calculated = s2_squared / s1_squared;  
        f1 = n2 - 1;  
        f2 = n1 - 1;  
    }

    double p_critical = 1 - alpha / 2.0; ;
    double F_critical = f_ppf(p_critical, f1, f2);
    cout << to_string(F_critical);

    string result;
    result += "КРИТЕРИЙ ФИШЕРА (F-критерий) сравнения дисперсий двух выборок\n";
    result += "alpha = " + to_string(alpha) + ", n1 = " + to_string(n1) + ", n2 = " + to_string(n2) + "\n\n";

    result += "Параметры выборок:\n";
    result += "        n       x_avg       s^2\n";
    result += "1:     " + to_string(n1) + "   " + to_string(mean1) + "   " + to_string(s1_squared) + "\n";
    result += "2:     " + to_string(n2) + "   " + to_string(mean2) + "   " + to_string(s2_squared) + "\n\n";

    result += "F = " + to_string(F_calculated);
    result += "f1 = " + to_string(f1) + ", f2 = " + to_string(f2) + "\n";
    result += "F_crit(" + to_string(f1) + "," + to_string(f2) + ") = " + to_string(F_critical) + "\n\n";

    // Вывод решения
    if (F_calculated <= F_critical) {
        result += "F <= F_crit => ПРИНИМАЕМ H0: sigma1^2 = sigma2^2\n";
    }
    else {
        result += "F > F_crit => ОТВЕРГАЕМ H0: sigma1^2 != sigma2^2\n";
    }

    if (verbose) {
        cout << result;
    }

    return (F_calculated <= F_critical);
}



// ================= ФУНКЦИЯ ДЛЯ РАБОТЫ С ФАЙЛАМИ =================
inline void run_fisher(const string& input_filename = "fisher.inp",
    const string& output_filename = "fisher.out",
    double alpha = 0.05) {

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

    // Выполняем критерий Фишера
    bool result = fisher_test(sample1, sample2, alpha, true);

    // Записываем результаты в файл
    ofstream outfile(output_filename);
    if (outfile.is_open()) {
        outfile << "РЕЗУЛЬТАТЫ КРИТЕРИЯ ФИШЕРА" << endl;
        outfile << "==========================" << endl;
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

        outfile << "Результат: дисперсии " << (result ? "РАВНЫ" : "НЕ РАВНЫ") << endl;

        outfile.close();
        cout << "Результаты сохранены в файл: " << output_filename << endl;
    }
}