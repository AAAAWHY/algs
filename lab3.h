#include "Util.h"
inline void lab3_normal_mls_from_file(const string& filename) {
    cout << "Лабораторная работа №3: Оценка параметров нормального распределения МНК" << endl;
    cout << "======================================================================" << endl;

    InputData input = read_input_file(filename);

    // ПУНКТ 2: Сортировка данных
    vector<double> y = input.data;
    sort(y.begin(), y.end());

    int n = y.size();

    // ПУНКТ 3: Вычисление математических ожиданий и ковариационной матрицы порядковых статистик
    vector<double> alpha(n);  // вектор математических ожиданий

    // Создаем матрицу V размерности n×n
    double** V = new double* [n];
    for (int i = 0; i < n; i++) {
        V[i] = new double[n];
        for (int j = 0; j < n; j++) {
            V[i][j] = 0.0;
        }
    }

    // Вычисляем alpha и V по формулам (2.72)-(2.75) из учебника
    for (int i = 0; i < n; i++) {
        double pr = (double)(i + 1) / (n + 1);  // вероятность для i-й порядковой статистики
        ordern(n, pr, pr, alpha[i], V[i][i]);

        for (int j = i + 1; j < n; j++) {
            double ps = (double)(j + 1) / (n + 1);
            double er, vrs;
            ordern(n, pr, ps, er, vrs);
            V[i][j] = vrs;
            V[j][i] = vrs;  // симметрия
        }
    }

    // ПУНКТ 4: Оценка параметров методом наименьших квадратов по формуле (2.70)

    // Матрица X размерности n×2 согласно (2.69)
    double** X = new double* [n];
    for (int i = 0; i < n; i++) {
        X[i] = new double[2];
        X[i][0] = 1.0;        // первый столбец - единицы
        X[i][1] = alpha[i];   // второй столбец - математические ожидания порядковых статистик
    }

    // Вектор наблюдений y (уже отсортирован)

    // Вычисляем оценку параметров по формуле (2.70): b = (X^T · V^(-1) · X)^(-1) · X^T · V^(-1) · y

    // Шаг 1: Вычисляем V^(-1) - обратную ковариационную матрицу
    double** V_inv = InverseMatrix(V, n);

    // Шаг 2: Вычисляем X^T
    double** XT = TransMatrix(n, 2, X);

    // Шаг 3: Вычисляем X^T · V^(-1)
    double** XT_V_inv = MultiplyMatrix(2, n, n, n, XT, V_inv);

    // Шаг 4: Вычисляем X^T · V^(-1) · X
    double** XT_V_inv_X = MultiplyMatrix(2, n, n, 2, XT_V_inv, X);

    // Шаг 5: Обращаем матрицу (X^T · V^(-1) · X)
    double** inv_XT_V_inv_X = InverseMatrix(XT_V_inv_X, 2);

    // Шаг 6: Преобразуем вектор y в матрицу для умножения
    double** y_mat = new double* [n];
    for (int i = 0; i < n; i++) {
        y_mat[i] = new double[1];
        y_mat[i][0] = y[i];
    }

    // Шаг 7: Вычисляем X^T · V^(-1) · y
    double** XT_V_inv_y_mat = MultiplyMatrix(2, n, n, 1, XT_V_inv, y_mat);

    // Шаг 8: Вычисляем b = (X^T · V^(-1) · X)^(-1) · X^T · V^(-1) · y
    double** b_mat = MultiplyMatrix(2, 2, 2, 1, inv_XT_V_inv_X, XT_V_inv_y_mat);

    // Параметры: a = b[0], sigma = b[1]
    double a_est = b_mat[0][0];
    double sigma_est = b_mat[1][0];

    // ПУНКТ 5: Вычисление матрицы рассеяния оценок параметров по формуле (2.71)
    double** cov_matrix = new double* [2];
    for (int i = 0; i < 2; i++) {
        cov_matrix[i] = new double[2];
        for (int j = 0; j < 2; j++) {
            cov_matrix[i][j] = sigma_est * sigma_est * inv_XT_V_inv_X[i][j];
        }
    }

    // Сохранение результатов в файл
    string results;
    results += "ЛАБОРАТОРНАЯ РАБОТА №3: НОРМАЛЬНОЕ РАСПРЕДЕЛЕНИЕ (МНК)\n";
    results += "======================================================\n\n";

    results += "Результаты оценки параметров:\n";
    results += "Параметр сдвига (alpha) = " + to_string(a_est) + "\n";
    results += "Параметр масштаба (sigma) = " + to_string(sigma_est) + "\n\n";

    for (double p : input.P) {
        double z_p = norm_ppf(p);
        double quantile = a_est + z_p * sigma_est;
        results += "x_" + to_string(p) + " = " + to_string(quantile) + " (z = " + to_string(z_p) + ")\n";
    }

    write_results_to_file("lab3.out", results);
    cout << "\nРезультаты сохранены в файл: lab3.out" << endl;
    // Освобождение памяти
    clearMemory(V, n);
    clearMemory(X, n);
    clearMemory(V_inv, n);
    clearMemory(XT, 2);
    clearMemory(XT_V_inv, 2);
    clearMemory(XT_V_inv_X, 2);
    clearMemory(inv_XT_V_inv_X, 2);
    clearMemory(y_mat, n);
    clearMemory(XT_V_inv_y_mat, 2);
    clearMemory(b_mat, 2);
    clearMemory(cov_matrix, 2);
}


// ================= ФУНКЦИЯ ДЛЯ РАБОТЫ С ФАЙЛАМИ =================
inline void run_lab3(const string& input_filename = "lab3.inp",
    const string& output_filename = "lab3.out") {

    cout << "Лабораторная работа №3: Оценка параметров нормального распределения МНК" << endl;
    cout << "Файл входных данных: " << input_filename << endl;

    // Используем существующую функцию
    lab3_normal_mls_from_file(input_filename);
}