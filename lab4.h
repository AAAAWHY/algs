#include "Util.h"
inline void lab4_weibull_mls_from_file(const string& filename) {
    cout << "Лабораторная работа 4: Оценка параметров Вейбулла МНК" << endl;
    cout << "========================================================" << endl;

    InputData input = read_input_file(filename);

    vector<double> x = input.data;
    sort(x.begin(), x.end());

    int n = x.size();

    vector<double> y(n);  
    vector<double> z(n);  

    for (int i = 0; i < n; i++) {
        y[i] = log(x[i]);  
        double p = (double)(i + 1) / (n + 1);  
        z[i] = log(-log(1 - p));  
    }

    vector<double> alpha(n);
    double** V = new double* [n];
    for (int i = 0; i < n; i++) {
        V[i] = new double[n];
        for (int j = 0; j < n; j++) V[i][j] = 0.0;
    }

    for (int i = 0; i < n; i++) {
        double pr = (double)(i + 1) / (n + 1);
        orderw(n, pr, pr, alpha[i], V[i][i]);

        for (int j = i + 1; j < n; j++) {
            double ps = (double)(j + 1) / (n + 1);
            double er, vrs;
            orderw(n, pr, ps, er, vrs);
            V[i][j] = vrs;
            V[j][i] = vrs;
        }
    }

    double** X = new double* [n];
    for (int i = 0; i < n; i++) {
        X[i] = new double[2];
        X[i][0] = 1.0;        
        X[i][1] = alpha[i];   
    }

    double** y_mat = new double* [n];
    for (int i = 0; i < n; i++) {
        y_mat[i] = new double[1];
        y_mat[i][0] = y[i];
    }

    double** V_inv = InverseMatrix(V, n);
    double** XT = TransMatrix(n, 2, X);
    double** XT_V_inv = MultiplyMatrix(2, n, n, n, XT, V_inv);
    double** XT_V_inv_X = MultiplyMatrix(2, n, n, 2, XT_V_inv, X);
    double** inv_XT_V_inv_X = InverseMatrix(XT_V_inv_X, 2);
    double** XT_V_inv_y_mat = MultiplyMatrix(2, n, n, 1, XT_V_inv, y_mat);
    double** b_mat = MultiplyMatrix(2, 2, 2, 1, inv_XT_V_inv_X, XT_V_inv_y_mat);

    double a_est = b_mat[0][0];  
    double sigma_est = b_mat[1][0];  

    double c_est = exp(a_est); 
    double b_est = 1.0 / sigma_est; 

    double** cov_matrix = new double* [2];
    for (int i = 0; i < 2; i++) {
        cov_matrix[i] = new double[2];
        for (int j = 0; j < 2; j++) {
            cov_matrix[i][j] = sigma_est * sigma_est * inv_XT_V_inv_X[i][j];
        }
    }

    cout << "\nРЕЗУЛЬТАТЫ ОЦЕНКИ ПАРАМЕТРОВ ВЕЙБУЛЛА МНК:" << endl;
    cout << "Параметр формы (b) = " << b_est << endl;
    cout << "Параметр масштаба (c) = " << c_est << endl;
    cout << "Преобразованные параметры: a = " << a_est << ", sigma = " << sigma_est << endl;

    // Квантили Вейбулла
    cout << "\nКВАНТИЛИ РАСПРЕДЕЛЕНИЯ ВЕЙБУЛЛА:" << endl;
    for (double p : input.P) {
        double quantile = c_est * pow(-log(1 - p), 1.0 / b_est);
        cout << "x_" << p << " = " << quantile << endl;
    }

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
inline void run_lab4(const string& input_filename = "lab4.inp",
    const string& output_filename = "lab4.out") {

    cout << "Лабораторная работа №4: Оценка параметров распределения Вейбулла МНК" << endl;
    cout << "Файл входных данных: " << input_filename << endl;

    lab4_weibull_mls_from_file(input_filename);

    ofstream outfile(output_filename);
    if (outfile.is_open()) {
        outfile << "ЛАБОРАТОРНАЯ РАБОТА №4" << endl;
        outfile << "=======================" << endl;
        outfile << "Файл входных данных: " << input_filename << endl << endl;


        outfile.close();
        cout << "Результаты сохранены в файл: " << output_filename << endl;
    }
}