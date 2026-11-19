#include "user_funs.h"
#include <cmath>

matrix ff0T(matrix x, matrix ud1, matrix ud2) // funkcja celu dla przypadku testowego
{
    matrix y; // y zawiera warto�� funkcji celu
    y = pow(x(0) - ud1(0), 2) + pow(x(1) - ud1(1), 2); // ud1 zawiera wsp�rz�dne szukanego optimum
    return y;
}

matrix ff0R(matrix x, matrix ud1, matrix ud2) // funkcja celu dla problemu rzeczywistego
{
    matrix y; // y zawiera warto�� funkcji celu
    matrix Y0 = matrix(2, 1), // Y0 zawiera warunki pocz�tkowe
            MT = matrix(2,
                        new double[2]{m2d(x), 0.5}); // MT zawiera moment si�y dzia�aj�cy na wahad�o oraz czas dzia�ania
    matrix *Y = solve_ode(df0, 0, 0.1, 20, Y0, ud1, MT); // rozwi�zujemy r�wnanie r�niczkowe
    int n = get_len(Y[0]); // d�ugo�� rozwi�zania
    double teta_max = Y[1](0, 0); // szukamy maksymalnego wychylenia wahad�a
    for (int i = 1; i < n; ++i)
        if (teta_max < Y[1](i, 0))
            teta_max = Y[1](i, 0);
    y = abs(teta_max - m2d(ud1)); // warto�� funkcji celu (ud1 to za�o�one maksymalne wychylenie)
    Y[0].~matrix(); // usuwamy z pami�ci rozwi�zanie RR
    Y[1].~matrix();
    return y;
}

matrix df0(double t, matrix Y, matrix ud1, matrix ud2) {
    matrix dY(2, 1); // definiujemy wektor pochodnych szukanych funkcji
    double m = 1, l = 0.5, b = 0.5, g = 9.81; // definiujemy parametry modelu
    double I = m * pow(l, 2);
    dY(0) = Y(1); // pochodna z po�o�enia to pr�dko��
    dY(1) = ((t <= ud2(1)) * ud2(0) - m * g * l * sin(Y(0)) - b * Y(1)) / I; // pochodna z pr�dko�ci to przyspieszenie
    return dY;
}

matrix ff1T(matrix x, matrix ud1, matrix ud2) {
    matrix y;
    y = -cos(0.1 * x()) * exp(-pow(0.1 * x() - 2 * M_PI, 2)) + 0.002 * pow(0.1 * x, 2);
    return y;
}

matrix ff1R(matrix x, matrix ud1, matrix ud2) {
    matrix y;
    matrix Y0 = matrix(3, new double[3]{5, 1, 20});

    matrix *Y = solve_ode(df1, 0, 1, 2000, Y0, ud1, x);
    int n = get_len(Y[0]);
    double max_temp = Y[1](0, 2);
    for (int i = 1; i < n; ++i)
        if (max_temp < Y[1](i, 2))
            max_temp = Y[1](i, 2);
    y = abs(max_temp - 50);
    delete[] Y;
    return y;
}

matrix df1(double t, matrix Y, matrix ud1, matrix ud2) {
    double a = 0.98, b = 0.63, g = 9.81; // a - wspolczynnik lepkosci cieczy, b - wspolczynnik zwezenia strumienia
                                         // cieczy, g - przyspieszenie ziemskie
    double PA = 1.5, TA = 90, PB = 1; // PA-pole podstawy, TA - temperatura, PB - pole podstawy zbiornik B
    double DB = 0.00365665, Fin = 0.01,
           Tin = 20; // DB - pole przekroju, Fin - szybkosc wlewania si� wody do zbiornika B, Tin - temperatura wody

    matrix dY(3, 1);

    double FAout = Y(0) > 0 ? a * b * m2d(ud2) * 1e-4 * sqrt(2 * g * Y(0) / PA) : 0;

    double FBout = Y(1) > 0 ? a * b * DB * sqrt(2 * g * Y(1) / PB) : 0;

    dY(0) = -FAout;
    dY(1) = FAout + Fin - FBout;
    dY(2) = Fin / Y(1) * (Tin - Y(2)) + FAout / Y(1) * (TA - Y(2));
    return dY;
}


matrix ff2T(matrix x, matrix ud1, matrix ud2) {
    matrix y;
    y = pow(x(0), 2) + pow(x(1), 2) - cos(2.5 * M_PI * x(0)) - cos(2.5 * M_PI * x(1)) + 2;
    return y;
}


matrix ff2R(matrix x, matrix ud1, matrix ud2) {
    matrix y;
    matrix Y0(2, 1), Y_ref(2, new double[2]{3.14, 0});

    matrix *Y = solve_ode(df2, 0, 0.1, 100, Y0, Y_ref, x);
    int n = get_len(Y[0]);
    y = 0;

    for (int i = 0; i < n - 1; ++i) {
        y = y + 10 * pow(Y_ref(0) - Y[1](i, 0), 2) + pow(Y_ref(1) - Y[1](i, 1), 2) +
            pow(x(0) * (Y_ref(0) - Y[1](i, 0)) + x(1) * (Y_ref(1) - Y[1](i, 1)), 2);
    }
    y = y * 0.1;
    delete[] Y;

    return y;
}

matrix df2(double t, matrix Y, matrix ud1, matrix ud2) {

    //
    double mr = 1, mc = 5, l = 2, b = 0.25;
    double I = mr * l * l / 3 + mc * l * l;
    matrix dY(2, 1);
    dY(0) = Y(1);
    dY(1) = (ud2(0) * (ud1(0) - Y(0)) + ud2(1) * (ud1(1) - Y(1)) - b * Y(1)) / I;
    return dY;
}


// lab 3
matrix ff3Ta(matrix x, matrix ud1, matrix ud2) {
    matrix y;

    double arg = norm(x);
    y = (arg == 0.0) ? 1.0 : std::sin(arg) / arg;

    // Pierwsze ograniczenie: x(0) >= 1.
    if (-x(0) + 1.0 > 0.0)
        y = y + ud2 * std::pow(-x(0) + 1.0, 2);

    // Drugie ograniczenie: x(1) >= 1.
    if (-x(1) + 1.0 > 0.0)
        y = y + ud2 * std::pow(-x(1) + 1.0, 2);

    // Trzecie ograniczenie: norm(x) <= a.
    double g3 = arg - m2d(ud1);

    if (g3 > 0.0)
        y = y + ud2 * std::pow(g3, 2);

    return y;
}

matrix ff3Tb(matrix x, matrix ud1, matrix ud2) {
    matrix y;

    double arg = norm(x);
    y = (arg == 0.0) ? 1.0 : std::sin(arg) / arg;

    double g1 = -x(0) + 1.0;
    double g2 = -x(1) + 1.0;
    double g3 = arg - m2d(ud1);

    // Bariera działa tylko we wnętrzu obszaru.
    if (g1 >= 0.0 || g2 >= 0.0 || g3 >= 0.0)
        return matrix(1e10);

    y = y - ud2 / g1;
    y = y - ud2 / g2;
    y = y - ud2 / g3;

    return y;
}

double lab3_x_at_height(const matrix *Y, double height) {
    int n = get_len(Y[0]);

    for (int i = 1; i < n; ++i) {
        double y1 = Y[1](i - 1, 2);
        double y2 = Y[1](i, 2);

        // Pierwsze przecięcie zadanej wysokości podczas opadania.
        if (y1 > height && y2 <= height) {
            double x1 = Y[1](i - 1, 0);
            double x2 = Y[1](i, 0);
            double q = (y1 - height) / (y1 - y2);

            return x1 + q * (x2 - x1);
        }
    }

    return NAN;
}

matrix ff3R(matrix x, matrix ud1, matrix ud2) {
    matrix y;

    double init[4] = {0.0, x(0), 100.0, 0.0};
    matrix Y0(4, init);

    matrix *Y = solve_ode(df3, 0.0, 0.01, 7.0, Y0, ud1, x(1));

    double x50 = lab3_x_at_height(Y, 50.0);
    double xend = lab3_x_at_height(Y, 0.0);

    delete[] Y;

    if (!std::isfinite(x50) || !std::isfinite(xend))
        return matrix(1e10);

    // Minimalizacja ujemnego zasięgu.
    y = -xend;

    // Pierwsze ograniczenie: |v0x| <= 10.
    if (std::abs(x(0)) - 10.0 > 0.0)
        y = y + ud2 * std::pow(std::abs(x(0)) - 10.0, 2);

    // Drugie ograniczenie: |omega| <= 10.
    if (std::abs(x(1)) - 10.0 > 0.0)
        y = y + ud2 * std::pow(std::abs(x(1)) - 10.0, 2);

    // Trzecie ograniczenie: x50 należy do przedziału [3, 7].
    if (std::abs(x50 - 5.0) - 2.0 > 0.0)
        y = y + ud2 * std::pow(std::abs(x50 - 5.0) - 2.0, 2);

    return y;
}

matrix df3(double t, matrix Y, matrix ud1, matrix ud2) {

    double C = 0.47, r = 0.12, m = 0.6, ro = 1.2, g = 9.81;

    double S = M_PI * r * r, Dx = 0.5 * C * ro * S * Y(1) * abs(Y(1)),

           Dy = 0.5 * C * ro * S * Y(3) * abs(Y(3)),

           FMx = M_PI * ro * Y(3) * m2d(ud2) * pow(r, 3),

           FMy = M_PI * ro * Y(1) * m2d(ud2) * pow(r, 3);

    // tworzymy wektor czterech pochodnych
    matrix dY(4, 1);

    // pochodna polozenia poziomego
    dY(0) = Y(1);

    // pochodna predkosci poziomej
    dY(1) = (-Dx - FMx) / m;

    // pochodna polozenia pionowego
    dY(2) = Y(3);

    // pochodna predkosci pionowej
    dY(3) = (-m * g - Dy - FMy) / m;

    return dY;
}
