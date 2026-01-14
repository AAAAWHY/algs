#include "Util.h"
inline double NormalMinFunction(vector<double> xsimpl) {
    double a = xsimpl[0];
    double sigma = xsimpl[1];

    if (sigma <= 0) return 1e10;

    double s1 = 0, s2 = 0, s3 = 0, s4 = 0;
    int k = 0;

    for (int i = 0; i < nesm.n; i++) {
        double z = (nesm.x[i] - a) / sigma;
        double d = norm_pdf(z);
        double p = norm_cdf(z);
        double psi = d / (1. - p);

        s1 += (1. - nesm.r[i]) * (nesm.x[i] - xsimpl[0]);
        s2 += (1. - nesm.r[i]) * pow(nesm.x[i] - xsimpl[0], 2);
        s3 += nesm.r[i] * psi;
        s4 += nesm.r[i] * psi * z;
        k += 1 - nesm.r[i];
    }

    double c1 = s1 + sigma * s3;
    double c2 = s2 + sigma * sigma * (s4 - k);
    double result = c1 * c1 + c2 * c2;

    return result;
}


inline void lab1_normal_mle_from_file(const string& filename) {
    cout << "Лаба 1:Нормальное распределение" << endl;

    InputData input = read_input_file(filename);


    nesm.n = input.sample_size;
    nesm.x = input.data;
    nesm.r = input.censorizes;


    double sum = 0, sum_sq = 0;
    int count_observed = 0;

    for (int i = 0; i < nesm.n; i++) {
        if (nesm.r[i] == 1) {
            sum += nesm.x[i];
            sum_sq += nesm.x[i] * nesm.x[i];
            count_observed++;
        }
    }

    vector<double> x0(2);
    x0[0] = sum / count_observed;
    x0[1] = sqrt((sum_sq - sum * sum / count_observed) / (count_observed - 1));

    cout << "Начальное приближение:a0=" << x0[0] << " sigma=" << x0[1] << endl;


    int iterations = neldermead(x0, input.eps, NormalMinFunction);

    cout << "Результаты:" << endl;
    cout << "a=" << x0[0] << endl;
    cout << "sigma=" << x0[1] << endl;
    cout << "Итераций:" << iterations << endl << endl << endl;



    string results;
    results += "Нормальное распределение\n";
    results += "Начальное приближение:a0=" + to_string(x0[0]) + " sigma=" + to_string(x0[1]) + "\n";
    results += "Результаты:\n";
    results += "a=" + to_string(x0[0]) + "\n";
    results += "sigma=" + to_string(x0[1]) + "\n";
    results += "Итераций:" + to_string(iterations) + "\n";

    write_results_to_file("lab1.out", results);


    double a_est = x0[0];
    double sigma_est = x0[1];
    auto km_curve = kaplan_meier(nesm.x, nesm.r);
    vector<pair<double, double>> theoretical_curve;
    for (const auto& point : km_curve) {
        double z = (point.first - a_est) / sigma_est;
        double survival = 1.0 - norm_cdf(z);  // S(x) = 1 - F(x)
        theoretical_curve.push_back({ point.first, survival });
    }

    plot_with_gnuplot(km_curve, theoretical_curve, "lab1Kaplan_plot");

    vector<pair<double, double>> empirical_distribution;
    vector<pair<double, double>> theoretical_distribution;

    for (const auto& point : km_curve) {
        // Эмпирическая функция распределения
        double empirical_F = 1.0 - point.second;
        empirical_distribution.push_back({ point.first, empirical_F });

        // Теоретическая функция распределения (нормальная)
        double z = (point.first - a_est) / sigma_est;
        double theoretical_F = norm_cdf(z);  // F(x) = Φ(z)
        theoretical_distribution.push_back({ point.first, theoretical_F });
    }

    plot_distribution_with_gnuplot(empirical_distribution, theoretical_distribution, "lab1_distribution");
}


// ================= ФУНКЦИЯ ДЛЯ РАБОТЫ С ФАЙЛАМИ =================
inline void run_lab1(const string& input_filename = "lab1.inp",
    const string& output_filename = "lab1.out") {

    cout << "Лабораторная работа 1" << endl;

    lab1_normal_mle_from_file(input_filename);

    ifstream infile("lab1.out");
    if (infile.is_open()) {
        string content((istreambuf_iterator<char>(infile)),
            istreambuf_iterator<char>());
        infile.close();

        ofstream outfile(output_filename);
        outfile << "ЛАБОРАТОРНАЯ РАБОТА №1" << endl;
        outfile << "=======================" << endl;
        outfile << "Файл входных данных: " << input_filename << endl << endl;
        outfile << content;
        outfile.close();

        cout << "Результаты сохранены в файл: " << output_filename << endl;
    }
}