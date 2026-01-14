#include "Util.h"
inline double WeibullMinFunction(vector<double> xsimpl) {
    double b = xsimpl[0];  // параметр формы

    if (b <= 0) return 1e10;

    double s1 = 0, s2 = 0, s3 = 0;
    int k = 0;

    // Вычисляем сумму x_i^b для наблюдаемых данных
    for (int i = 0; i < nesm.n; i++) {
        if (nesm.r[i] == 0) {  // наблюдаемые данные (r=0)
            s1 += pow(nesm.x[i], b);
            k++;
        }
    }

    if (k == 0) return 1e10;

    // Оценка параметра масштаба c согласно формуле (2.58) из учебника
    double c = pow(s1 / k, 1.0 / b);

    // Вычисляем минимизируемую функцию согласно формуле из лабораторной работы
    for (int i = 0; i < nesm.n; i++) {
        if (nesm.r[i] == 0) {  // наблюдаемые данные
            double z = pow(nesm.x[i], b) / pow(c, b);
            s2 += log(z);      // Σln(z)
            s3 += z * log(z);  // Σ[z·ln(z)]
        }
    }

    // Минимизируемая функция согласно лабораторной работе
    // F = s3 - s2 - k
    double result = s3 - s2 - k;
    return result * result;  // минимизируем квадрат
}




//inline double WeibullMinFunction(vector<double> xsimpl) {
//    double b = xsimpl[0];  // параметр формы
//
//    if (b <= 0) return 1e10;
//
//    double s1 = 0, s2 = 0, s3 = 0;
//    int k = 0;
//
//    // ВЫЧИСЛЯЕМ СУММУ x_i^b ДЛЯ ВСЕХ ДАННЫХ (наблюдаемых И цензурированных)
//    for (int i = 0; i < nesm.n; i++) {
//        // ИЗМЕНЕНИЕ 1: убираем условие nesm.r[i] == 0
//        s1 += pow(nesm.x[i], b);
//
//        // k считаем только для наблюдаемых данных
//        if (nesm.r[i] == 0) {
//            k++;
//        }
//    }
//
//    if (k == 0) return 1e10;
//
//    // Оценка параметра масштаба c согласно формуле (2.58) из учебника
//    // ИЗМЕНЕНИЕ 2: используем сумму по ВСЕМ данным
//    double c = pow(s1 / k, 1.0 / b);
//
//    // Вычисляем минимизируемую функцию
//    for (int i = 0; i < nesm.n; i++) {
//        double z = pow(nesm.x[i], b) / pow(c, b);
//
//        if (nesm.r[i] == 0) {
//            // Наблюдаемые данные: Σln(z) и Σ[z·ln(z)]
//            s2 += log(z);
//            s3 += z * log(z);
//        }
//        else {
//            // ИЗМЕНЕНИЕ 3: Добавляем вклад цензурированных данных
//            // Для цензурированных: только Σ[z·ln(z)]
//            s3 += z * log(z);
//        }
//    }
//
//    // Минимизируемая функция согласно лабораторной работе
//    // F = s3 - s2 - k
//    double result = s3 - s2 - k;
//    return result * result;
//}




// Функция для вычисления функции распределения Вейбулла
inline double weibull_cdf(double x, double b, double c) {
    if (x <= 0) return 0;
    return 1 - exp(-pow(x / c, b));
}

// Функция для вычисления квантилей Вейбулла
inline double weibull_quantile(double p, double b, double c) {
    if (p <= 0 || p >= 1) return 0;
    return c * pow(-log(1 - p), 1.0 / b);
}

inline void lab2_weibull_mle_from_file(const string& filename) {
    cout << "Лабораторная работа №2: Оценка параметров распределения Вейбулла" << endl;

    InputData input = read_input_file(filename);

    nesm.n = input.sample_size;
    nesm.x = input.data;
    nesm.r = input.censorizes;

    double sum_log_x = 0;
    int count_observed = 0;

    for (int i = 0; i < nesm.n; i++) {
        if (nesm.r[i] == 0) {  // наблюдаемые данные (r=0)
            sum_log_x += log(nesm.x[i]);
            count_observed++;
        }
    }

    if (count_observed == 0) {
        cout << "Ошибка: нет наблюдаемых данных" << endl;
        return;
    }

    double mean_log_x = sum_log_x / count_observed;
    double b0 = 1.0 / abs(mean_log_x);  // xsimpl₀ = b = 1/|x̄|

    cout << "Начальное приближение: b0 = " << b0 << endl;

    vector<double> x0 = { b0 };
    int iterations = neldermead(x0, input.eps, WeibullMinFunction);

    double b_est = x0[0];

    double s1 = 0;
    int k = 0;
    for (int i = 0; i < nesm.n; i++) {
        if (nesm.r[i] == 0) {  
            s1 += pow(nesm.x[i], b_est);
            k++;
        }
    }
    double c_est = pow(s1 / k, 1.0 / b_est);  

    cout << "результат:" << endl;
    cout << "параметр формы (b) = " << b_est << endl;
    cout << "параметр масштаба (c) = " << c_est << endl;
    cout << "количество итераций: " << iterations << endl;
    cout << "количество наблюдаемых данных: " << k << endl;
    cout << "количество цензурированных данных: " << nesm.n - k << endl;

    string results;
    results += "ЛАБОРАТОРНАЯ РАБОТА №2: РАСПРЕДЕЛЕНИЕ ВЕЙБУЛЛА\n";
    results += "==============================================\n\n";
    results += "Параметры оценки:\n";
    results += "Объем выборки: " + to_string(nesm.n) + "\n";
    results += "Точность: " + to_string(input.eps) + "\n";
    results += "Доверительная вероятность: " + to_string(input.beta) + "\n\n";

    results += "Начальное приближение:\n";
    results += "b0 = " + to_string(b0) + "\n\n";

    results += "Результаты оценки параметров:\n";
    results += "Параметр формы (b) = " + to_string(b_est) + "\n";
    results += "Параметр масштаба (c) = " + to_string(c_est) + "\n";
    results += "Количество итераций: " + to_string(iterations) + "\n\n";

    results += "Статистика данных:\n";
    results += "Наблюдаемые данные: " + to_string(k) + "\n";
    results += "Цензурированные данные: " + to_string(nesm.n - k) + "\n\n";

    results += "Квантили распределения Вейбулла:\n";
    for (double p : input.P) {
        double quantile = weibull_quantile(p, b_est, c_est);
        results += "x_" + to_string(p) + " = " + to_string(quantile) + "\n";
    }

    write_results_to_file("lab2.out", results);
}


// ================= ФУНКЦИЯ ДЛЯ РАБОТЫ С ФАЙЛАМИ =================
inline void run_lab2(const string& input_filename = "lab2.inp",
    const string& output_filename = "lab2.out") {

    cout << "Лабораторная работа №2: Оценка параметров распределения Вейбулла" << endl;
    cout << "Файл входных данных: " << input_filename << endl;

    lab2_weibull_mle_from_file(input_filename);

    // Дополнительно копируем вывод в файл
    ifstream infile("lab2.out");
    if (infile.is_open()) {
        string content((istreambuf_iterator<char>(infile)),
            istreambuf_iterator<char>());
        infile.close();

        ofstream outfile(output_filename);
        outfile << content;
        outfile.close();

        cout << "Результаты сохранены в файл: " << output_filename << endl;
    }
}