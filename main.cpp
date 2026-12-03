/*********************************************
Kod stanowi uzupelnienie materialow do cwiczen
w ramach przedmiotu metody optymalizacji.
Kod udostepniony na licencji CC BY-SA 3.0
Autor: dr inz. Lukasz Sztangret
Katedra Informatyki Stosowanej i Modelowania
Akademia Gorniczo-Hutnicza
Data ostatniej modyfikacji: 15.09.2026
*********************************************/

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <vector>
#include "opt_alg.h"

void lab0();
void lab1();
void lab2();
void lab3();
void lab4();
void lab5();
void lab6();
void lab4Generate();


int main() {
    try {
        // lab4Generate();
        lab4();
    } catch (string EX_INFO) {
        cerr << "ERROR:\n";
        cerr << EX_INFO << endl << endl;
    }
    return 0;
}


// ################## LAB 0 ##################

void lab0() {
    double epsilon;
    int Nmax;
    matrix lb, ub;
    solution opt;

    if (1) // Funkcja testowa
    {
        epsilon = 1e-2;
        Nmax = 10000;
        lb = matrix(2, 1, -5);
        ub = matrix(2, 1, 5);

        matrix a(2, 1);
        a(0) = -1;
        a(1) = 2;

        opt = MC(ff0T, 2, lb, ub, epsilon, Nmax, a);
        cout << opt << endl << endl;

        solution::clear_calls();

        int *n = get_size(opt.ud);
        cout << n[0] << '\t' << n[1] << endl << endl;
    }

    if (1) // Wahadlo
    {
        Nmax = 1000;
        epsilon = 1e-2;
        lb = 0, ub = 5;

        double teta_opt = 1;

        opt = MC(ff0R, 1, lb, ub, epsilon, Nmax, teta_opt);
        cout << opt << endl << endl;

        solution::clear_calls();

        ofstream Sout("optymalicja_lab0.csv");
        Sout << opt.ud;
        Sout.close();

        matrix Y0 = matrix(2, 1);
        matrix MT = matrix(2, new double[2]{m2d(opt.x), 0.5});

        matrix *Y = solve_ode(df0, 0, 0.1, 20, Y0, NAN, MT);

        Sout.open("symulacja_lab0.csv");
        Sout << hcat(Y[0], Y[1]);
        Sout.close();

        Y[0].~matrix();
        Y[1].~matrix();
    }
}


// ################## LAB 1 ##################

void lab1() {
    double epsilon = 1e-4;
    double gamma = 1e-5;
    int Nmax = 1000;

    // Funkcja testowa
    double d = 1.0;
    double alfa[] = {1.5, 2.0, 3.0};

    random_device rd;
    default_random_engine gen(rd());
    uniform_real_distribution<double> dist(-100.0, 100.0);

    vector<double> punkty(100);

    for (int i = 0; i < 100; i++) {
        punkty[i] = dist(gen);
    }

    int liczba_prob = 0;

    cout << setprecision(12);

    for (double alpha: alfa) {
        cout << "\n===== ALFA = " << alpha << " =====\n";

        for (int i = 0; i < liczba_prob; i++) {
            double x0 = punkty[i];
            double *p = nullptr;

            cout << "\nProba: " << i + 1 << endl;
            cout << "x0 = " << x0 << endl;

            try {
                solution::clear_calls();

                p = expansion(ff1T, x0, d, alpha, Nmax);

                int calls_exp = solution::f_calls;

                cout << "Przedzial: [" << p[0] << ", " << p[1] << "]" << endl;

                cout << "Ekspansja calls: " << calls_exp << endl;

                solution::clear_calls();

                solution wynik_fib = fib(ff1T, p[0], p[1], epsilon);

                int calls_fib = solution::f_calls;

                cout << "Fibonacci x = " << wynik_fib.x(0) << endl;

                cout << "Fibonacci y = " << wynik_fib.y(0) << endl;

                cout << "Fibonacci calls = " << calls_fib << endl;

                cout << "Fibonacci flag = " << wynik_fib.flag << endl;

                solution::clear_calls();

                try {
                    solution wynik_lag = lag(ff1T, p[0], p[1], epsilon, gamma, Nmax);

                    cout << "Lagrange x = " << wynik_lag.x(0) << endl;

                    cout << "Lagrange y = " << wynik_lag.y(0) << endl;

                    cout << "Lagrange calls = " << solution::f_calls << endl;

                    cout << "Lagrange flag = " << wynik_lag.flag << endl;
                } catch (const string &blad) {
                    cout << "Lagrange x = brak" << endl;
                    cout << "Lagrange y = brak" << endl;

                    cout << "Lagrange calls = " << solution::f_calls << endl;

                    cout << "Lagrange flag = 0" << endl;
                    cout << "Lagrange blad: " << blad << endl;
                }
            } catch (const string &blad) {
                cout << "BLAD: " << blad << endl;
            }

            delete[] p;
        }
    }

    // Optymalizacja bez ekspansji
    cout << "\n===== BEZ EKSPANSJI =====\n";

    double a = -100.0;
    double b = 100.0;

    solution::clear_calls();

    solution fib_bez = fib(ff1T, a, b, epsilon);

    cout << "\nFibonacci bez ekspansji:\n";
    cout << fib_bez << endl;

    solution::clear_calls();

    try {
        solution lag_bez = lag(ff1T, a, b, epsilon, gamma, Nmax);

        cout << "\nLagrange bez ekspansji:\n";
        cout << lag_bez << endl;
    } catch (const string &blad) {
        cout << "Lagrange blad: " << blad << endl;
        cout << "Lagrange calls: " << solution::f_calls << endl;
    }

    // Problem rzeczywisty
    cout << "\n--- PROBLEM RZECZYWISTY ---\n";

    double DA_start = 0.005;

    solution::clear_calls();

    double *p_tank = expansion(ff1R, DA_start, 0.0001, 1.5, Nmax);

    int calls_tank_exp = solution::f_calls;

    cout << "Przedzial DA: [" << p_tank[0] << ", " << p_tank[1] << "]" << endl;

    cout << "Ekspansja calls: " << calls_tank_exp << endl;

    solution::clear_calls();

    solution opt_tank = fib(ff1R, p_tank[0], p_tank[1], 1e-5);

    int calls_tank_fib = solution::f_calls;

    cout << "\nFibonacci: zbiorniki" << endl;

    cout << "Optymalne DA (m^2): " << opt_tank.x(0) << endl;

    cout << "Optymalne DA (cm^2): " << opt_tank.x(0) * 1e4 << endl;

    cout << "Wartosc funkcji: " << opt_tank.y(0) << endl;

    cout << "Fibonacci calls: " << calls_tank_fib << endl;

    cout << "Fibonacci flag: " << opt_tank.flag << endl;

    solution::clear_calls();

    solution opt_tank_lag = lag(ff1R, p_tank[0], p_tank[1], 1e-5, gamma, Nmax);

    int calls_tank_lag = solution::f_calls;

    cout << "\nLagrange: zbiorniki" << endl;

    cout << "Optymalne DA (m^2): " << opt_tank_lag.x(0) << endl;

    cout << "Optymalne DA (cm^2): " << opt_tank_lag.x(0) * 1e4 << endl;

    cout << "Wartosc funkcji: " << opt_tank_lag.y(0) << endl;

    cout << "Lagrange calls: " << calls_tank_lag << endl;

    cout << "Lagrange flag: " << opt_tank_lag.flag << endl;

    matrix Y0(3, new double[3]{5.0, 1.0, 20.0});

    matrix *Y = solve_ode(df1, 0, 1, 2000, Y0, NAN, opt_tank.x);

    matrix *Y_lag = solve_ode(df1, 0, 1, 2000, Y0, NAN, opt_tank_lag.x);

    double max_fib = Y[1](0, 2);
    double max_lag = Y_lag[1](0, 2);

    for (int i = 1; i <= 2000; i++) {
        if (Y[1](i, 2) > max_fib) {
            max_fib = Y[1](i, 2);
        }

        if (Y_lag[1](i, 2) > max_lag) {
            max_lag = Y_lag[1](i, 2);
        }
    }

    cout << "\nMAX TEMPERATURY:" << endl;

    cout << "Fibonacci: " << max_fib << " C" << endl;

    cout << "Lagrange: " << max_lag << " C" << endl;

    cout << "\nSYMULACJA - WYBRANE PUNKTY\n";

    cout << "t\tVA_Fib\tVA_Lag\tVB_Fib\tVB_Lag\tTB_Fib\tTB_Lag\n";

    int czasy[] = {0, 1, 2, 5, 10, 50, 100, 200, 500, 1000, 1500, 2000};

    cout << fixed << setprecision(6);

    for (int t: czasy) {
        cout << t << "\t" << Y[1](t, 0) << "\t" << Y_lag[1](t, 0) << "\t" << Y[1](t, 1) << "\t" << Y_lag[1](t, 1)
             << "\t" << Y[1](t, 2) << "\t" << Y_lag[1](t, 2) << "\n";
    }

    ofstream file("symulacja_lab1.csv");

    if (!file.is_open()) {
        delete[] Y;
        delete[] Y_lag;
        delete[] p_tank;
        throw string("nie mozna otworzyc pliku symulacja_lab1.csv");
    }

    file << fixed << setprecision(10);

    file << "t;VA_Fibonacci;VA_Lagrange;"
         << "VB_Fibonacci;VB_Lagrange;"
         << "TB_Fibonacci;TB_Lagrange\n";

    for (int i = 0; i <= 2000; i++) {
        file << i << ";" << Y[1](i, 0) << ";" << Y_lag[1](i, 0) << ";" << Y[1](i, 1) << ";" << Y_lag[1](i, 1) << ";"
             << Y[1](i, 2) << ";" << Y_lag[1](i, 2) << "\n";
    }

    file.close();

    cout << "\nZapisano symulacja_lab1.csv" << endl;

    matrix DA_test = 0.005;

    matrix Y0_test(3, new double[3]{5.0, 1.0, 20.0});

    matrix *Y_test = solve_ode(df1, 0, 1, 2000, Y0_test, NAN, DA_test);

    double max_TB = Y_test[1](0, 2);

    for (int i = 1; i <= 2000; i++) {
        if (Y_test[1](i, 2) > max_TB) {
            max_TB = Y_test[1](i, 2);
        }
    }

    cout << "\nTEST MODELU ZBIORNIKOW:" << endl;

    cout << "DA = 50 cm^2" << endl;

    cout << "Max temp TB = " << max_TB << " C" << endl;

    delete[] Y;
    delete[] Y_lag;
    delete[] Y_test;
    delete[] p_tank;
}


// ################## LAB 2 ##################

void lab2() {
    try {
        double epsilon = 1e-3;
        int Nmax = 1000;

        double alpha_HJ = 0.62;
        double alpha_R = 2.72;
        double beta_R = 0.45;

        double s_tab[3] = {0.1, 0.05, 0.01};

        random_device rd;
        mt19937 gen(rd());
        uniform_real_distribution<double> dist(-1.0, 1.0);

        cout << "=== LAB 2 ===" << endl;
        cout << "epsilon = " << epsilon << ", Nmax = " << Nmax << endl;

        cout << "HJ alpha = " << alpha_HJ << endl;
        cout << "Rosen alpha = " << alpha_R << ", beta = " << beta_R << endl;

        // ZADANIE 5A
        ofstream tab1("lab2_tabela1.csv");

        tab1 << "s;x0_1;x0_2;"
             << "HJ_x1;HJ_x2;HJ_y;HJ_calls;HJ_flag;HJ_global;"
             << "R_x1;R_x2;R_y;R_calls;R_flag;R_global\n";

        tab1 << fixed << setprecision(10);

        matrix x0_wykres(2, 1);
        bool znaleziono_wykres = false;

        double s_wykres = s_tab[0];

        for (int k = 0; k < 3; ++k) {
            double s = s_tab[k];

            cout << "\nKrok s = " << s << endl;

            for (int i = 0; i < 100; ++i) {
                matrix x0(2, 1);

                x0(0) = dist(gen);
                x0(1) = dist(gen);

                solution::clear_calls();

                solution opt_HJ = HJ(ff2T, x0, s, alpha_HJ, epsilon, Nmax);

                int calls_HJ = solution::f_calls;

                bool glob_HJ = opt_HJ.flag == 1 && norm(opt_HJ.x) < 0.1;

                solution::clear_calls();

                solution opt_R = Rosen(ff2T, x0, matrix(2, 1, s), alpha_R, beta_R, epsilon, Nmax);

                int calls_R = solution::f_calls;

                bool glob_R = opt_R.flag == 1 && norm(opt_R.x) < 0.1;

                tab1 << s << ";" << x0(0) << ";" << x0(1) << ";" << opt_HJ.x(0) << ";" << opt_HJ.x(1) << ";"
                     << opt_HJ.y(0) << ";" << calls_HJ << ";" << opt_HJ.flag << ";" << (glob_HJ ? "TAK" : "NIE") << ";"
                     << opt_R.x(0) << ";" << opt_R.x(1) << ";" << opt_R.y(0) << ";" << calls_R << ";" << opt_R.flag
                     << ";" << (glob_R ? "TAK" : "NIE") << endl;

                if (!znaleziono_wykres && k == 0 && glob_HJ && glob_R) {
                    x0_wykres = x0;
                    znaleziono_wykres = true;
                }
            }

            cout << "Zakonczono 100 prob dla s = " << s << endl;
        }

        tab1.close();

        // POZIOMICE
        if (!znaleziono_wykres) {
            x0_wykres(0) = 0.12;
            x0_wykres(1) = -0.16;
        }

        cout << "\nPunkt do poziomic: " << trans(x0_wykres) << endl;

        solution::clear_calls();

        solution wyk_HJ = HJ(ff2T, x0_wykres, s_wykres, alpha_HJ, epsilon, Nmax);

        ofstream poziomice_HJ("lab2_poziomice_HJ.csv");

        poziomice_HJ << wyk_HJ.ud;
        poziomice_HJ.close();

        solution::clear_calls();

        solution wyk_R = Rosen(ff2T, x0_wykres, matrix(2, 1, s_wykres), alpha_R, beta_R, epsilon, Nmax);

        ofstream poziomice_R("lab2_poziomice_Rosen.csv");

        poziomice_R << wyk_R.ud;
        poziomice_R.close();

        // ZADANIE 5B
        double s_real = 0.1;

        matrix x0_real(2, 1);

        x0_real(0) = 4.0;
        x0_real(1) = 7.0;

        cout << "\nPROBLEM RZECZYWISTY" << endl;
        cout << "Punkt startowy: " << trans(x0_real) << endl;

        solution::clear_calls();

        solution real_HJ = HJ(ff2R, x0_real, s_real, alpha_HJ, epsilon, Nmax);

        int calls_real_HJ = solution::f_calls;

        solution::clear_calls();

        solution real_R = Rosen(ff2R, x0_real, matrix(2, 1, s_real), alpha_R, beta_R, epsilon, Nmax);

        int calls_real_R = solution::f_calls;

        ofstream tab3("lab2_tabela3.csv");

        tab3 << "s;k1_HJ;k2_HJ;Q_HJ;calls_HJ;flag_HJ;"
             << "k1_R;k2_R;Q_R;calls_R;flag_R\n";

        tab3 << fixed << setprecision(10);

        tab3 << s_real << ";" << real_HJ.x(0) << ";" << real_HJ.x(1) << ";" << real_HJ.y(0) << ";" << calls_real_HJ
             << ";" << real_HJ.flag << ";" << real_R.x(0) << ";" << real_R.x(1) << ";" << real_R.y(0) << ";"
             << calls_real_R << ";" << real_R.flag << endl;

        tab3.close();

        cout << "\nWynik Hooke-Jeeves:" << endl;
        cout << "k = " << trans(real_HJ.x) << endl;
        cout << "Q = " << real_HJ.y << endl;
        cout << "calls = " << calls_real_HJ << endl;

        cout << "\nWynik Rosenbrock:" << endl;
        cout << "k = " << trans(real_R.x) << endl;
        cout << "Q = " << real_R.y << endl;
        cout << "calls = " << calls_real_R << endl;

        // SYMULACJA
        matrix Y0(2, 1);
        matrix Yref(2, 1);

        Yref(0) = 3.14;
        Yref(1) = 0.0;

        double t0 = 0.0;
        double dt = 0.1;
        double tend = 100.0;

        matrix *Y_HJ = solve_ode(df2, t0, dt, tend, Y0, Yref, real_HJ.x);

        matrix *Y_R = solve_ode(df2, t0, dt, tend, Y0, Yref, real_R.x);

        ofstream sym_HJ("lab2_symulacja_HJ.csv");
        ofstream sym_R("lab2_symulacja_Rosen.csv");

        sym_HJ << hcat(Y_HJ[0], Y_HJ[1]);
        sym_R << hcat(Y_R[0], Y_R[1]);

        sym_HJ.close();
        sym_R.close();

        delete[] Y_HJ;
        delete[] Y_R;

        matrix kontrola(2, 1);

        kontrola(0) = 5;
        kontrola(1) = 5;

        cout << "\nKontrola Q(5,5) = " << ff2R(kontrola, NAN, NAN) << endl;

        cout << "\nZapisano wszystkie pliki CSV." << endl;
        cout << "KONIEC LAB 2" << endl;
    } catch (string ex_info) {
        cout << "Blad w lab2():\n" << ex_info << endl;
    }
}


// ################## LAB 3 ##################

void lab3() {
    const double epsilon = 1e-4;
    const int Nmax = 10000;

    const double c_ex = 1.0;
    const double c_in = 10.0;

    const double dc_ex = 2.0;
    const double dc_in = 0.5;

    const double a_tab[3] = {4.0, 4.4934, 5.0};

    // CZESC 1 - FUNKCJA TESTOWA
    // 100 losowych punktow startowych dla kazdego a.

    ofstream t1("lab3_tabela1.csv");
    ofstream t2("lab3_tabela2.csv");

    if (!t1 || !t2)
        throw string("lab3: blad otwarcia tabel 1/2");

    t1 << fixed << setprecision(10);
    t2 << fixed << setprecision(10);

    t1 << "Parametr a;Lp.;x1(0);x2(0);Zewnetrzna funkcja kary;;;;;Wewnetrzna funkcja kary;;;;\n";
    t1 << ";;;;x1*;x2*;r*;y*;Liczba wywolan funkcji celu;x1*;x2*;r*;y*;Liczba wywolan funkcji celu\n";

    t2 << "Parametr a;Zewnetrzna funkcja kary;;;;;Wewnetrzna funkcja kary;;;;\n";
    t2 << ";x1*;x2*;r*;y*;Liczba wywolan funkcji celu;x1*;x2*;r*;y*;Liczba wywolan funkcji celu\n";

    for (double a_val: a_tab) {
        matrix a(a_val), x0;

        double sum_ex[5] = {};
        double sum_in[5] = {};

        int count_ex = 0;
        int count_in = 0;

        for (int i = 0; i < 100; ++i) {
            // Losujemy punkt scisle w obszarze dopuszczalnym.
            do {
                x0 = 5 * rand_mat(2, 1) + 1;
            } while (x0(0) <= 1 || x0(1) <= 1 || norm(x0) >= a_val);

            // Zewnetrzna funkcja kary
            solution::clear_calls();

            solution ex = pen(ff3Ta, x0, c_ex, dc_ex, epsilon, Nmax, a);

            int calls_ex = solution::f_calls;

            // Wewnetrzna funkcja kary
            solution::clear_calls();

            solution in = pen(ff3Tb, x0, c_in, dc_in, epsilon, Nmax, a);

            int calls_in = solution::f_calls;

            double re = norm(ex.x);
            double ri = norm(in.x);

            // y* to oryginalna funkcja celu bez kary.
            double ye = (re < 1e-12) ? 1.0 : sin(re) / re;
            double yi = (ri < 1e-12) ? 1.0 : sin(ri) / ri;

            // Do srednich zaliczamy zakonczone i skonczone wyniki.
            if (ex.flag == 1 && std::isfinite(ye) && std::isfinite(re)) {
                double values[5] = {ex.x(0), ex.x(1), re, ye, double(calls_ex)};

                for (int k = 0; k < 5; ++k)
                    sum_ex[k] += values[k];

                ++count_ex;
            }

            if (in.flag == 1 && std::isfinite(yi) && std::isfinite(ri)) {
                double values[5] = {in.x(0), in.x(1), ri, yi, double(calls_in)};

                for (int k = 0; k < 5; ++k)
                    sum_in[k] += values[k];

                ++count_in;
            }

            // Zapis do tabeli 1
            t1 << a_val << ';' << i + 1 << ';' << x0(0) << ';' << x0(1) << ';' << ex.x(0) << ';' << ex.x(1) << ';' << re
               << ';' << ye << ';' << calls_ex << ';' << in.x(0) << ';' << in.x(1) << ';' << ri << ';' << yi << ';'
               << calls_in << '\n';
        }

        // Wartosci srednie do tabeli 2
        t2 << a_val;

        for (int k = 0; k < 5; ++k) {
            t2 << ';' << (count_ex ? sum_ex[k] / count_ex : NAN);
        }

        for (int k = 0; k < 5; ++k) {
            t2 << ';' << (count_in ? sum_in[k] / count_in : NAN);
        }

        t2 << '\n';

        cout << "a=" << a_val << " zakonczono 100 prob (zew: " << count_ex << ", wew: " << count_in << ")\n";
    }

    t1.close();
    t2.close();

    // CZESC 2 - PROBLEM RZECZYWISTY

    // Staly punkt poczatkowy pozwala odtworzyc wynik.
    matrix x0(2, 1);

    x0(0) = -0.1;
    x0(1) = 9.0;

    solution::clear_calls();

    solution opt = pen(ff3R, x0, c_ex, dc_ex, epsilon, Nmax);

    const int calls_real = solution::f_calls;

    if (opt.flag != 1) {
        cerr << "UWAGA: metoda kary osiagnela limit wywolan; sprawdzam rozwiazanie.\n";
    }

    // Kontrola przedzialow [-10,10].
    double v = std::max(-10.0, std::min(10.0, opt.x(0)));
    double omega = std::max(-10.0, std::min(10.0, opt.x(1)));

    double x50, xend;

    if (!ball_flight_metrics(v, omega, x50, xend)) {
        throw string("lab3: brak prawidlowej trajektorii po optymalizacji");
    }

    // Weryfikacja ograniczenia 3 <= x50 <= 7.
    // Gdy wynik jest minimalnie poza obszarem,
    // korygujemy predkosc poczatkowa przez bisekcje.

    if (x50 < 3.0 || x50 > 7.0) {
        const double target = (x50 > 7.0) ? 7.0 - 2e-6 : 3.0 + 2e-6;

        double lo = -10.0;
        double hi = 10.0;
        double xlo, xhi, dummy;

        if (!ball_flight_metrics(lo, omega, xlo, dummy) || !ball_flight_metrics(hi, omega, xhi, dummy) ||
            (xlo - target) * (xhi - target) > 0.0) {
            throw string("lab3: nie da sie spelnic ograniczenia x50 dla omega");
        }

        double flo = xlo - target;

        for (int i = 0; i < 70; ++i) {
            double mid = 0.5 * (lo + hi);
            double xm;

            if (!ball_flight_metrics(mid, omega, xm, dummy)) {
                throw string("lab3: blad trajektorii podczas korekty");
            }

            if (flo * (xm - target) <= 0.0) {
                hi = mid;
            } else {
                lo = mid;
                flo = xm - target;
            }
        }

        v = 0.5 * (lo + hi);

        if (!ball_flight_metrics(v, omega, x50, xend)) {
            throw string("lab3: blad weryfikacji po korekcie");
        }

        cout << "Skorygowano v0x, aby spelnic ograniczenie na wysokosci 50 m.\n";
    }

    // Ostateczna kontrola.
    // Nie zapisujemy wyniku, ktory narusza ograniczenia.
    if (!std::isfinite(x50) || !std::isfinite(xend) || v < -10.0 || v > 10.0 || omega < -10.0 || omega > 10.0 ||
        x50 < 3.0 || x50 > 7.0) {
        throw string("lab3: wynik nie spelnia ograniczen - odrzucam go");
    }

    opt.x(0) = v;
    opt.x(1) = omega;

    // Rzeczywisty zasieg, bez wartosci funkcji kary.
    opt.y = xend;

    cout << fixed << setprecision(10);

    cout << "WYNIK LAB 3: v0x=" << v << ", omega=" << omega << ", x50=" << x50 << ", xend=" << xend
         << ", wywolania=" << calls_real << "\n";

    // TABELA 3
    ofstream t3("lab3_tabela3.csv");

    if (!t3) {
        throw string("lab3: blad zapisu tabeli 3");
    }

    t3 << fixed << setprecision(10);

    t3 << "v0x(0);omega(0);v0x*;omega*;xend*;x* dla y=50m;Liczba wywolan funkcji celu\n";

    t3 << x0(0) << ';' << x0(1) << ';' << v << ';' << omega << ';' << xend << ';' << x50 << ';' << calls_real << '\n';

    t3.close();

    // SYMULACJA
    // Zapis tylko do chwili uderzenia w ziemie.

    matrix Y0(4, new double[4]{0.0, v, 100.0, 0.0});

    matrix *Y = solve_ode(df3, 0.0, 0.01, 7.0, Y0, NAN, omega);

    ofstream sym("symulacja_lab3.csv");

    if (!sym) {
        delete[] Y;
        throw string("lab3: blad zapisu symulacji");
    }

    sym << fixed << setprecision(10) << "t;x;y\n";

    const int n = get_len(Y[0]);

    for (int i = 0; i < n; ++i) {
        const double ti = Y[0](i);
        const double xi = Y[1](i, 0);
        const double yi = Y[1](i, 2);

        // Wyznaczenie chwili uderzenia przez interpolacje.
        if (i > 0 && yi <= 0.0) {
            const double yp = Y[1](i - 1, 2);
            const double k = yp / (yp - yi);

            const double impactT = Y[0](i - 1) + k * (ti - Y[0](i - 1));

            const double impactX = Y[1](i - 1, 0) + k * (xi - Y[1](i - 1, 0));

            sym << impactT << ';' << impactX << ";0.0000000000\n";

            break;
        }

        sym << ti << ';' << xi << ';' << yi << '\n';
    }

    sym.close();
    delete[] Y;

    cout << "Zapisano CSV: tabela1, tabela2, tabela3, symulacja.\n";

    // TEST MODELU
    // Wartosci kontrolne z instrukcji:
    // v0x=5, omega=10
    // x50 ok. 21.61 m
    // xend ok. 41.41 m

    double x50_test, xend_test;

    if (!ball_flight_metrics(5.0, 10.0, x50_test, xend_test)) {
        throw string("lab3: blad testu kontrolnego modelu pilki");
    }

    cout << "TEST MODELU v0x=5, omega=10: x50=" << x50_test << ", xend=" << xend_test
         << " (oczekiwane ok. 21.61, 41.41)\n";
}

// ################## LAB 4 ##################
void lab4() {
    double epsilon, h;
    int Nmax;
    matrix x0;
    solution opt;

    if (1) // Funkcja testowa -> Tabela 1, Tabela 2, Wykresy
    {
        epsilon = 1e-3;
        Nmax = 5000;

        double kroki[3] = {0.05, 0.25, -0.1}; // -0.1 = wersja zmiennokrokowa (M. zk.)
        string nazwy_krokow[3] = {"0.05", "0.25", "M. zk."};

        // 100 wspolnych punktow startowych z przedzialu [-2, 2] x [-2, 2]
        vector<matrix> punkty(100, matrix(2, 1));
        for (int i = 0; i < 100; ++i)
            punkty[i] = 4 * rand_mat(2, 1) - 2;

        ofstream Sout1("lab4_tabela1.csv");
        ofstream Sout2("lab4_tabela2.csv");
        Sout1 << fixed << setprecision(10);
        Sout2 << fixed << setprecision(10);

        Sout1 << "Dlugosc kroku;Lp.;x1(0);x2(0);"
              << "Metoda najszybszego spadku;;;;;;"
              << "Metoda gradientow sprzezonych;;;;;;"
              << "Metoda Newtona;;;;;;\n";
        Sout1 << ";;;;x1*;x2*;y*;f_calls;g_calls;Minimum globalne [TAK/NIE];"
              << "x1*;x2*;y*;f_calls;g_calls;Minimum globalne [TAK/NIE];"
              << "x1*;x2*;y*;f_calls;g_calls;H_calls;Minimum globalne [TAK/NIE]\n";

        Sout2 << "Dlugosc kroku;"
              << "Metoda najszybszego spadku;;;;;;"
              << "Metoda gradientow sprzezonych;;;;;;"
              << "Metoda Newtona;;;;;;\n";
        Sout2 << ";x1*;x2*;y*;f_calls;g_calls;Liczba minimow globalnych;"
              << "x1*;x2*;y*;f_calls;g_calls;Liczba minimow globalnych;"
              << "x1*;x2*;y*;f_calls;g_calls;H_calls;Liczba minimow globalnych\n";

        for (int k = 0; k < 3; ++k) {
            h = kroki[k];
            double sum_SD[5] = {}, sum_CG[5] = {}, sum_N[6] = {};
            int glob_SD = 0, glob_CG = 0, glob_N = 0;

            for (int i = 0; i < 100; ++i) {
                x0 = punkty[i];

                // 1. Metoda najszybszego spadku (SD)
                solution::clear_calls();
                opt.x = matrix(2, 1, NAN);
                opt.y = NAN;
                opt.flag = 0;
                try {
                    opt = SD(ff4T, gf4T, x0, h, epsilon, Nmax);
                } catch (string) {
                    opt.flag = 0;
                }
                int f_SD = solution::f_calls, g_SD = solution::g_calls;
                double x1_SD = opt.x(0), x2_SD = opt.x(1), y_SD = opt.y(0);
                bool ok_SD = (opt.flag == 1 && norm(opt.x) < 0.1);
                if (ok_SD) {
                    sum_SD[0] += x1_SD;
                    sum_SD[1] += x2_SD;
                    sum_SD[2] += y_SD;
                    sum_SD[3] += f_SD;
                    sum_SD[4] += g_SD;
                    ++glob_SD;
                }

                // 2. Metoda gradientow sprzezonych (CG)
                solution::clear_calls();
                opt.x = matrix(2, 1, NAN);
                opt.y = NAN;
                opt.flag = 0;
                try {
                    opt = CG(ff4T, gf4T, x0, h, epsilon, Nmax);
                } catch (string) {
                    opt.flag = 0;
                }
                int f_CG = solution::f_calls, g_CG = solution::g_calls;
                double x1_CG = opt.x(0), x2_CG = opt.x(1), y_CG = opt.y(0);
                bool ok_CG = (opt.flag == 1 && norm(opt.x) < 0.1);
                if (ok_CG) {
                    sum_CG[0] += x1_CG;
                    sum_CG[1] += x2_CG;
                    sum_CG[2] += y_CG;
                    sum_CG[3] += f_CG;
                    sum_CG[4] += g_CG;
                    ++glob_CG;
                }

                // 3. Metoda Newtona
                solution::clear_calls();
                opt.x = matrix(2, 1, NAN);
                opt.y = NAN;
                opt.flag = 0;
                try {
                    opt = Newton(ff4T, gf4T, Hf4T, x0, h, epsilon, Nmax);
                } catch (string) {
                    opt.flag = 0;
                }
                int f_N = solution::f_calls, g_N = solution::g_calls, H_N = solution::H_calls;
                double x1_N = opt.x(0), x2_N = opt.x(1), y_N = opt.y(0);
                bool ok_N = (opt.flag == 1 && norm(opt.x) < 0.1);
                if (ok_N) {
                    sum_N[0] += x1_N;
                    sum_N[1] += x2_N;
                    sum_N[2] += y_N;
                    sum_N[3] += f_N;
                    sum_N[4] += g_N;
                    sum_N[5] += H_N;
                    ++glob_N;
                }

                Sout1 << nazwy_krokow[k] << ';' << (i + 1) << ';' << x0(0) << ';' << x0(1) << ';' << x1_SD << ';'
                      << x2_SD << ';' << y_SD << ';' << f_SD << ';' << g_SD << ';' << (ok_SD ? "TAK" : "NIE") << ';'
                      << x1_CG << ';' << x2_CG << ';' << y_CG << ';' << f_CG << ';' << g_CG << ';'
                      << (ok_CG ? "TAK" : "NIE") << ';' << x1_N << ';' << x2_N << ';' << y_N << ';' << f_N << ';' << g_N
                      << ';' << H_N << ';' << (ok_N ? "TAK" : "NIE") << '\n';
            }

            // Srednie do Tabeli 2 (tylko z minimow globalnych)
            Sout2 << nazwy_krokow[k];
            for (int j = 0; j < 5; ++j)
                Sout2 << ';' << (glob_SD ? sum_SD[j] / glob_SD : NAN);
            Sout2 << ';' << glob_SD;
            for (int j = 0; j < 5; ++j)
                Sout2 << ';' << (glob_CG ? sum_CG[j] / glob_CG : NAN);
            Sout2 << ';' << glob_CG;
            for (int j = 0; j < 6; ++j)
                Sout2 << ';' << (glob_N ? sum_N[j] / glob_N : NAN);
            Sout2 << ';' << glob_N << '\n';
        }
        Sout1.close();
        Sout2.close();

        // Sciezki iteracji dla jednego punktu startowego x0 -> arkusz "Wykresy"
        x0 = matrix(2, 1);
        x0(0) = -0.5;
        x0(1) = 1.2;

        matrix ud_tab[9];
        int max_iter = 0;
        for (int k = 0; k < 3; ++k) {
            solution::clear_calls();
            opt = SD(ff4T, gf4T, x0, kroki[k], epsilon, Nmax);
            ud_tab[k] = opt.ud;
            max_iter = max(max_iter, get_size(opt.ud)[0]);

            solution::clear_calls();
            opt = CG(ff4T, gf4T, x0, kroki[k], epsilon, Nmax);
            ud_tab[3 + k] = opt.ud;
            max_iter = max(max_iter, get_size(opt.ud)[0]);

            solution::clear_calls();
            opt = Newton(ff4T, gf4T, Hf4T, x0, kroki[k], epsilon, Nmax);
            ud_tab[6 + k] = opt.ud;
            max_iter = max(max_iter, get_size(opt.ud)[0]);
        }

        ofstream SoutW("lab4_wykresy.csv");
        SoutW << fixed << setprecision(10);
        SoutW << "Nr iteracji;Metoda najszybszego spadku;;;;;;Metoda gradientow sprzezonych;;;;;;Metoda Newtona;;;;;\n";
        SoutW << ";0.05;;0.25;;M. zk.;;0.05;;0.25;;M. zk.;;0.05;;0.25;;M. zk.;\n";
        SoutW << ";x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*;x1*;x2*\n";
        for (int it = 0; it < max_iter; ++it) {
            SoutW << it;
            for (int m = 0; m < 9; ++m) {
                if (it < get_size(ud_tab[m])[0])
                    SoutW << ';' << ud_tab[m](it, 0) << ';' << ud_tab[m](it, 1);
                else
                    SoutW << ";;";
            }
            SoutW << '\n';
        }
        SoutW.close();
    }

    if (1) // Regresja liniowa -> Tabela 3, Wykres
    {
        epsilon = 1e-3;
        h = -0.1;
        Nmax = 10000;

        matrix X(5, 100), Y(1, 100), y_pred(1, 100);
        ifstream Sin("XData_lab_4.txt");
        Sin >> X;
        Sin.close();
        Sin.open("YData_lab_4.txt");
        Sin >> Y;
        Sin.close();

        ofstream Sout("lab4_tabela3.csv");
        Sout << fixed << setprecision(10);
        Sout << "Lp.;Metoda najszybszego spadku;;;;;;;;;Metoda gradientow sprzezonych;;;;;;;;\n";
        Sout << ";theta0*;theta1*;theta2*;theta3*;theta4*;J(theta*);MAE;f_calls;g_calls;"
             << "theta0*;theta1*;theta2*;theta3*;theta4*;J(theta*);MAE;f_calls;g_calls\n";

        matrix best_theta_SD(5, 1), best_theta_CG(5, 1);
        double min_J_SD = 1e30, min_J_CG = 1e30;

        for (int i = 0; i < 10; ++i) {
            x0 = randn_mat(5, 1);

            // SD
            solution::clear_calls();
            opt = SD(ff4R, gf4R, x0, h, epsilon, Nmax);
            int f_SD = solution::f_calls, g_SD = solution::g_calls;
            matrix theta_SD = opt.x;
            double J_SD = opt.y(0);
            y_pred = trans(theta_SD) * X;
            double MAE = 0;
            for (int j = 0; j < 100; ++j)
                MAE += abs(m2d(y_pred(0, j) - Y(0, j)));
            double MAE_SD = MAE / 100.0;
            if (J_SD < min_J_SD) {
                min_J_SD = J_SD;
                best_theta_SD = theta_SD;
            }

            // CG
            solution::clear_calls();
            opt = CG(ff4R, gf4R, x0, h, epsilon, Nmax);
            int f_CG = solution::f_calls, g_CG = solution::g_calls;
            matrix theta_CG = opt.x;
            double J_CG = opt.y(0);
            y_pred = trans(theta_CG) * X;
            MAE = 0;
            for (int j = 0; j < 100; ++j)
                MAE += abs(m2d(y_pred(0, j) - Y(0, j)));
            double MAE_CG = MAE / 100.0;
            if (J_CG < min_J_CG) {
                min_J_CG = J_CG;
                best_theta_CG = theta_CG;
            }

            Sout << (i + 1) << ';' << theta_SD(0) << ';' << theta_SD(1) << ';' << theta_SD(2) << ';' << theta_SD(3)
                 << ';' << theta_SD(4) << ';' << J_SD << ';' << MAE_SD << ';' << f_SD << ';' << g_SD << ';'
                 << theta_CG(0) << ';' << theta_CG(1) << ';' << theta_CG(2) << ';' << theta_CG(3) << ';' << theta_CG(4)
                 << ';' << J_CG << ';' << MAE_CG << ';' << f_CG << ';' << g_CG << '\n';
        }
        Sout.close();

        // Dane do 2 wykresow dopasowania modelu -> arkusz "Wykres"
        matrix h_SD = trans(best_theta_SD) * X;
        matrix h_CG = trans(best_theta_CG) * X;
        ofstream SoutW("lab4_wykres.csv");
        SoutW << fixed << setprecision(10);
        SoutW << "h [100m];y_pomiar [m/s];h_SD [m/s];h_CG [m/s]\n";
        for (int i = 0; i < 100; ++i)
            SoutW << X(1, i) << ';' << Y(0, i) << ';' << h_SD(0, i) << ';' << h_CG(0, i) << '\n';
        SoutW.close();
    }

    if (1) // Test funkcji celu
    {
        matrix X(5, 100), Y(1, 100), J, dJ(5, 1), theta(5, 1, 0.1);
        ifstream Sin("XData_lab_4.txt");
        Sin >> X;
        Sin.close();
        Sin.open("YData_lab_4.txt");
        Sin >> Y;
        Sin.close();
        J = ff4R(theta);
        dJ = gf4R(theta);
        cout << J << endl << endl;
        cout << dJ << endl << endl;
    }
}

void lab4Generate() {
    char z;
    cout << "Czy na pewno chcesz generowac nowe dane uczace [t/n]? Stare zostana nadpisane!" << endl;
    cin >> z;
    if (z != 't') {
        cout << "Nie generuje nowych danych." << endl;
        return;
    }
    cout << "Generuje nowe dane." << endl;
    double hmin = 1, dh = 1, hmax = 100;
    int m = static_cast<int>(floor((hmax - hmin) / dh) + 1);
    matrix h(m, 1, hmin);
    for (int i = 1; i < m; ++i)
        h(i) = h(i - 1) + dh;
    int n = 4;
    matrix X(n + 1, m);
    matrix Y(1, m);
    matrix *y, y0(2, 1);
    for (int i = 0; i < m; ++i) {
        X(0, i) = 1;
        X(1, i) = h(i) / hmax;
        for (int j = 2; j < n + 1; ++j)
            X(j, i) = pow(X(1, i), j);
        y0(0) = h(i);
        y = solve_ode(df4, 0, 0.005, ceil(h(i) / 20) + 4, y0);
        int yn = get_len(y[0]);
        for (int j = 0; j < yn; ++j) {
            if (y[1](j, 0) < 0) {
                Y(0, i) = abs(y[1](j, 1)) + 0.05 * m2d(randn_mat()) * abs(y[1](j, 1));
                break;
            }
        }
        delete[] y;
    }
    ofstream Sout("lab4Dane.csv");
    Sout << hcat(trans(get_row(X, 1)), trans(Y)) << endl;
    Sout.close();
    Sout.open("XData_lab_4.txt");
    Sout << X;
    Sout.close();
    Sout.open("YData_lab_4.txt");
    Sout << Y;
    Sout.close();
}
//------------------------------------------------------------------------------

void lab5() {}

void lab6() {}
