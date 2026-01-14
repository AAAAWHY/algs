#pragma once
#include "Util.h"

inline double grubbs_critical_value(double alpha, int n, bool two_sided = true) {
    if (n < 3) return 0.0;

    int f = n - 2;
    double p = two_sided ? alpha / (2.0 * n) : alpha / n;

    double t_val = t_ppf(p, f);
    double numerator = t_val * t_val;
    double denominator = n * (n - 2 + numerator);
    return (n - 1) * sqrt(numerator / denominator);
}

inline bool grubbs_test(const vector<double>& data, double alpha = 0.05,
    bool two_sided = true, bool verbose = false) {
    bool test_result = true;
    int n = data.size();

    vector<double> sorted_data = data;
    sort(sorted_data.begin(), sorted_data.end());

    double x_min = sorted_data[0];
    double x_max = sorted_data[n - 1];

    double sum = 0.0, sum2 = 0.0;
    for (double x : sorted_data) {
        sum += x;
        sum2 += x * x;
    }

    double x_bar = sum / n;
    double s = sqrt((sum2 - n * x_bar * x_bar) / (n - 1));

    double u_min = (x_bar - x_min) / s;
    double u_max = (x_max - x_bar) / s;

    double u_crit = grubbs_critical_value(alpha, n, two_sided);

    string result;
    result += "=== КРИТЕРИЙ ГРАББСА ===\n";
    result += "Среднее = " + to_string(x_bar) + "\n";
    result += "Стандартное отклонение = " + to_string(s) + "\n";
    result += "Минимальное значение = " + to_string(x_min) +
        " (u_min = " + to_string(u_min) + ")\n";
    result += "Максимальное значение = " + to_string(x_max) +
        " (u_max = " + to_string(u_max) + ")\n";
    result += "Критическое значение u_alpha = " + to_string(u_crit) + "\n\n";

    bool min_anomalous = (u_min > u_crit);
    bool max_anomalous = (u_max > u_crit);

    result += "Минимальное значение " + to_string(x_min) + ": ";
    result += min_anomalous ? "АНОМАЛЬНОЕ (отвергаем H0)\n" : "не аномальное (принимаем H0)\n";

    result += "Максимальное значение " + to_string(x_max) + ": ";
    result += max_anomalous ? "АНОМАЛЬНОЕ (отвергаем H0)\n" : "не аномальное (принимаем H0)\n";

    if (!min_anomalous && !max_anomalous) {
        result += "• Аномальных значений не обнаружено\n";
        test_result = false;
    }

    if (verbose) {
        cout << result;
    }


    return test_result;
}

// Вспомогательная функция для тестирования критерия Граббса
inline void run_grubbs(const string& input_filename = "grubbs.inp",
    const string& output_filename = "grubbs.out",
    double alpha = 0.05) {

    // Чтение данных
    ifstream infile(input_filename);
    if (!infile.is_open()) return;

    string line;
    getline(infile, line);
    stringstream ss(line);

    vector<double> data;
    double value;
    while (ss >> value) data.push_back(value);
    infile.close();

    if (data.empty()) return;

    // Перехват вывода cout в строку
    streambuf* cout_buf = cout.rdbuf();
    stringstream captured_output;
    cout.rdbuf(captured_output.rdbuf());

    // Вызов метода (весь вывод теперь в captured_output)
    grubbs_test(data, alpha, true, true);

    // Восстановление cout
    cout.rdbuf(cout_buf);

    // Запись перехваченного вывода в файл
    ofstream outfile(output_filename);
    if (outfile.is_open()) {
        outfile << captured_output.str();
        outfile.close();
    }
}