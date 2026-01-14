#pragma once

#include <iostream>
#include <vector>
#include <cmath>
#include <windows.h>

#include <fstream>
#include <random>
#include "customBoost.h"
#include <random>

using namespace std;
using namespace boost::math;

struct InputData {
    int sample_size;
    double beta;
    double eps;
    vector<double> data;
    vector<int> censorizes;
    int kp;
    vector<double> P;
};


inline InputData read_input_file(const string& filename) {
    InputData input;
    ifstream file(filename);

    if (!file.is_open()) {
        return input;
    }

    string line;
    string current_section;

    try {
        while (getline(file, line)) {
            if (line.empty()) continue;

            line.erase(0, line.find_first_not_of(" \t"));
            line.erase(line.find_last_not_of(" \t") + 1);

            if (line == "Samples_size") {
                getline(file, line);
                input.sample_size = stoi(line);
                input.data.resize(input.sample_size);
            }
            else if (line == "beta") {
                getline(file, line);
                input.beta = stod(line);
            }
            else if (line == "eps_output") {
                getline(file, line);
                input.eps = stod(line);
            }
            else if (line == "Data") {
                for (int i = 0; i < input.sample_size; i++) {
                    if (!(file >> input.data[i])) {
                        cerr << "Ошибка чтения данных" << endl;
                        break;
                    }
                }
            }
            else if (line == "Censorizes") {
                input.censorizes.resize(input.sample_size);
                for (int i = 0; i < input.sample_size; i++) {
                    if (!(file >> input.censorizes[i])) {
                        cerr << "Ошибка чтения цензурирования" << endl;
                        break;
                    }
                }
            }
            else if (line == "kp") {
                getline(file, line);
                input.kp = stoi(line);
            }
            else if (line == "P") {
                input.P.resize(input.kp);
                for (int i = 0; i < input.kp; i++) {
                    if (!(file >> input.P[i])) {
                        cerr << "Ошибка чтения вероятностей P" << endl;
                        break;
                    }
                }
            }
        }
    }
    catch (const exception& e) {
        cerr << "Ошибка при чтении файла: " << e.what() << endl;
    }

    file.close();
    return input;
}


inline void write_results_to_file(const string& filename, const string& content) {
    ofstream outfile(filename);
    if (outfile.is_open()) {
        outfile << content;
        outfile.close();
    }
}

inline vector<pair<double, double>> kaplan_meier(const vector<double>& times,
    const vector<int>& censored) {
    vector<pair<double, double>> survival_curve;
    double S = 1.0;  // начальная вероятность выживания
    int n = times.size();

    // Сортируем данные по времени
    vector<size_t> indices(times.size());
    for (size_t i = 0; i < indices.size(); i++) {
        indices[i] = i;  // заполняем 0, 1, 2, 3, ...
    }
    sort(indices.begin(), indices.end(),
        [&](size_t i, size_t j) { return times[i] < times[j]; });

    for (size_t i = 0; i < indices.size(); i++) {
        if (censored[indices[i]] == 0) {  // событие произошло (не цензурировано)
            int at_risk = n - i;  // число в риске
            S *= (1.0 - 1.0 / at_risk);  // формула Каплана-Мейера
        }
        // Для цензурированных данных S не меняется

        survival_curve.push_back({ times[indices[i]], S });
    }

    return survival_curve;
}



inline int neldermead(vector<double>& x, double eps, double(*func)(vector<double>)) {
    const int n = x.size();
    const double alpha = 1.0, gamma = 2.0, rho = 0.5, sigma = 0.5;


    vector<vector<double>> simplex(n + 1, x);
    vector<double> fval(n + 1);


    for (int i = 1; i <= n; i++) {
        simplex[i] = x;
        double perturbation = (fabs(x[i - 1]) < 1e-10) ? 0.0005 : 0.05 * fabs(x[i - 1]);
        simplex[i][i - 1] += perturbation;
    }


    for (int i = 0; i <= n; i++) {
        fval[i] = func(simplex[i]);
    }

    int iter = 0;
    int max_iter = 1000;

    while (iter < max_iter) {
        int best = 0, worst = 0;
        for (int i = 1; i <= n; i++) {
            if (fval[i] < fval[best]) best = i;
            if (fval[i] > fval[worst]) worst = i;
        }

        int second_worst = (worst == 0) ? 1 : 0;
        for (int i = 0; i <= n; i++) {
            if (i != worst && fval[i] > fval[second_worst]) {
                second_worst = i;
            }
        }

        // Проверка сходимости
        double range = 0;
        for (int i = 0; i <= n; i++) {
            if (fval[i] > range) range = fval[i];
        }
        if (range - fval[best] < eps) break;

        // Центроид без худшей точки
        vector<double> centroid(n, 0.0);
        for (int i = 0; i <= n; i++) {
            if (i != worst) {
                for (int j = 0; j < n; j++) {
                    centroid[j] += simplex[i][j];
                }
            }
        }
        for (int j = 0; j < n; j++) {
            centroid[j] /= n;
        }

        // Отражение
        vector<double> reflected(n);
        for (int j = 0; j < n; j++) {
            reflected[j] = centroid[j] + alpha * (centroid[j] - simplex[worst][j]);
        }
        double f_refl = func(reflected);

        if (f_refl < fval[best]) {
            vector<double> expanded(n);
            for (int j = 0; j < n; j++) {
                expanded[j] = centroid[j] + gamma * (reflected[j] - centroid[j]);
            }
            double f_exp = func(expanded);

            if (f_exp < f_refl) {
                simplex[worst] = expanded;
                fval[worst] = f_exp;
            }
            else {
                simplex[worst] = reflected;
                fval[worst] = f_refl;
            }
        }
        else if (f_refl < fval[second_worst]) {
            simplex[worst] = reflected;
            fval[worst] = f_refl;
        }
        else {
            vector<double> contracted(n);
            if (f_refl < fval[worst]) {
                for (int j = 0; j < n; j++) {
                    contracted[j] = centroid[j] + rho * (reflected[j] - centroid[j]);
                }
            }
            else {
                for (int j = 0; j < n; j++) {
                    contracted[j] = centroid[j] + rho * (simplex[worst][j] - centroid[j]);
                }
            }
            double f_contr = func(contracted);

            if (f_contr < fval[worst]) {
                simplex[worst] = contracted;
                fval[worst] = f_contr;
            }
            else {
                for (int i = 0; i <= n; i++) {
                    if (i != best) {
                        for (int j = 0; j < n; j++) {
                            simplex[i][j] = simplex[best][j] + sigma * (simplex[i][j] - simplex[best][j]);
                        }
                        fval[i] = func(simplex[i]);
                    }
                }
            }
        }

        iter++;
    }

    int best = 0;
    for (int i = 1; i <= n; i++) {
        if (fval[i] < fval[best]) best = i;
    }
    x = simplex[best];

    return iter;
}





inline void plot_with_gnuplot(const vector<pair<double, double>>& km_curve,
    const vector<pair<double, double>>& theoretical_curve,
    const string& filename) {

    // Создаем файл с данными
    string data_filename = filename + "_data.txt";
    ofstream datafile(data_filename);

    datafile << "# X Empirical Theoretical" << endl;
    for (size_t i = 0; i < km_curve.size(); i++) {
        datafile << km_curve[i].first << " "
            << km_curve[i].second << " "
            << theoretical_curve[i].second << endl;
    }
    datafile.close();

    // Создаем скрипт для GNUplot
    string script_filename = filename + "_script.plt";
    ofstream script(script_filename);

    script << "set terminal png size 800,600" << endl;
    script << "set output '" << filename << "_plot.png'" << endl;
    script << "set title 'Kaplan-Meier vs Theoretical Distribution'" << endl;
    script << "set xlabel 'X'" << endl;
    script << "set ylabel 'Survival Probability S(X)'" << endl;
    script << "set grid" << endl;
    script << "plot '" << data_filename << "' using 1:2 with linespoints title 'Empirical (Kaplan-Meier)', \\" << endl;
    script << "     '" << data_filename << "' using 1:3 with lines title 'Theoretical Normal'" << endl;

    script.close();

    // Запускаем GNUplot
    string command = "gnuplot " + script_filename;
    system(command.c_str());

    cout << "График сохранен как: " << filename << "_plot.png" << endl;
}



inline void plot_distribution_with_gnuplot(const vector<pair<double, double>>& empirical_F,
    const vector<pair<double, double>>& theoretical_F,
    const string& filename) {

    // Создаем файл с данными
    string data_filename = filename + "_data.txt";
    ofstream datafile(data_filename);

    datafile << "# X Empirical_F Theoretical_F" << endl;
    for (size_t i = 0; i < empirical_F.size(); i++) {
        datafile << empirical_F[i].first << " "
            << empirical_F[i].second << " "
            << theoretical_F[i].second << endl;
    }
    datafile.close();

    // Создаем скрипт для GNUplot
    string script_filename = filename + "_script.plt";
    ofstream script(script_filename);

    script << "set terminal png size 800,600" << endl;
    script << "set output '" << filename << "_plot.png'" << endl;
    script << "set title 'Empirical vs Theoretical Distribution Function'" << endl;
    script << "set xlabel 'X'" << endl;
    script << "set ylabel 'Distribution Function F(X)'" << endl;
    script << "set yrange [0:1]" << endl;
    script << "set grid" << endl;
    script << "plot '" << data_filename << "' using 1:2 with linespoints title 'Empirical F(X)', \\" << endl;
    script << "     '" << data_filename << "' using 1:3 with lines title 'Theoretical Normal F(X)'" << endl;

    script.close();

    // Запускаем GNUplot
    string command = "gnuplot " + script_filename;
    system(command.c_str());

    cout << "График функции распределения сохранен как: " << filename << "_plot.png" << endl;
}