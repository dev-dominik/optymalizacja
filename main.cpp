/*********************************************
Kod stanowi uzupe?nienie materia??w do ?wicze?
w ramach przedmiotu metody optymalizacji.
Kod udost?pniony na licencji CC BY-SA 3.0
Autor: dr in?. ?ukasz Sztangret
Katedra Informatyki Stosowanej i Modelowania
Akademia G?rniczo-Hutnicza
Data ostatniej modyfikacji: 15.09.2026
*********************************************/

#include "opt_alg.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <string>

void lab0();
void lab1();
void lab1_test();
void lab2();
void lab2_zadanie();
void lab3();
void lab4();
void lab5();
void lab6();

int main() {
    try {
        // lab1();  // Pelne laboratorium
        // lab1_test(); // Test kontrolny zbiornikow
        // lab2();
        // lab2_zadanie();
        lab3();
    } catch (string EX_INFO) {
        cerr << EX_INFO << endl << endl;
    }
    return 0;
}

void lab0() {
    double epsilon; // dok?adno??
    int Nmax; // maksymalna liczba wywo?a? funkcji celu
    matrix lb, ub; // dolne oraz g?rne ograniczenie
    solution opt; // rozwi?zanie optymalne znalezione przez algorytm
    if (0) // Funkcja testowa
    {
        epsilon = 1e-2;
        Nmax = 10000;
        lb = matrix(2, 1, -5);
        ub = matrix(2, 1, 5);
        matrix a(2, 1); // dok?adne rozwi?zanie optymalne
        a(0) = -1;
        a(1) = 2;
        opt = MC(ff0T, 2, lb, ub, epsilon, Nmax, a); // wywo?anie procedury optymalizacji
        cout << opt << endl << endl; // wypisanie wyniku
        solution::clear_calls(); // wyzerowanie licznik?w
        int *n = get_size(opt.ud);
        cout << n[0] << '\t' << n[1] << endl << endl;
    }
    if (1) // Wahad?o
    {
        Nmax = 1000;
        epsilon = 1e-2;
        lb = 0, ub = 5;
        double teta_opt = 1; // maksymalne wychylenie wahad?a
        opt = MC(ff0R, 1, lb, ub, epsilon, Nmax, teta_opt); // wywo?anie procedury optymalizacji
        cout << opt << endl << endl; // wypisanie wyniku
        solution::clear_calls(); // wyzerowanie licznik?w

        // Zapis zmian warto?ci funckji celu do pliku
        ofstream Sout("optymalicja_lab0.csv"); // definiujemy strumie? do pliku .csv
        Sout << opt.ud; // zapisujemy wyniki w pliku
        Sout.close(); // zamykamy strumie?

        // Zapis symulacji do pliku csv
        matrix Y0 = matrix(2, 1), // Y0 zawiera warunki pocz?tkowe
                MT = matrix(2, new double[2]{m2d(opt.x),
                                             0.5}); // MT zawiera moment si?y dzia?aj?cy na wahad?o oraz czas dzia?ania
        matrix *Y = solve_ode(df0, 0, 0.1, 20, Y0, NAN, MT); // rozwi?zujemy r?wnanie r?niczkowe
        Sout.open("symulacja_lab0.csv"); // otwieramy plik .csv
        Sout << hcat(Y[0], Y[1]); // zapisyjemy wyniki w pliku
        Sout.close(); // zamykamy strumie?
        Y[0].~matrix(); // usuwamy z pami?ci rozwi?zanie RR
        Y[1].~matrix();
    }
}


void lab1_test() {
    const double DA_cm2 = 50.0;
    const double temperatura_oczekiwana = 61.2859;

    matrix Y0(3, new double[3]{5.0, 1.0, 20.0});
    matrix *Y = solve_ode(df1, 0.0, 1.0, 2000.0, Y0, NAN, matrix(DA_cm2));

    int n = get_len(Y[0]);
    double Tmax = Y[1](0, 2);
    double tmax = Y[0](0);

    for (int i = 1; i < n; ++i) {
        if (Y[1](i, 2) > Tmax) {
            Tmax = Y[1](i, 2);
            tmax = Y[0](i);
        }
    }

    cout << "Test kontrolny: DA = " << DA_cm2 << " cm2\n";
    cout << "Maksymalna temperatura B: " << Tmax << " C\n";
    cout << "Czas wystapienia maksimum: " << tmax << " s\n";
    cout << "Wartosc oczekiwana: " << temperatura_oczekiwana << " C\n";
    cout << "Roznica: " << abs(Tmax - temperatura_oczekiwana) << " C\n";

    delete[] Y;
}

void lab1() {
    double epsilon = 1e-2, gamma = 1e-4;
    int Nmax = 10000;
    double alpha[3] = {1.8, 2.7, 4.2};

    mt19937 gen(random_device{}());
    uniform_real_distribution<double> losuj(-100, 100);

    ofstream Sout("wyniki_lab1.csv");

    Sout << "alpha;proba;x0;a;b;f_exp;"
         << "x_fib;y_fib;f_fib;rodzaj_fib;"
         << "x_lag;y_lag;f_lag;rodzaj_lag\n";

    for (int j = 0; j < 3; ++j) {
        for (int i = 0; i < 100; ++i) {
            double x0 = losuj(gen);
            double a = 0, b = 0;
            int f_exp = 0;

            solution opt_fib, opt_lag;
            int f_fib = 0, f_lag = 0;

            string rodzaj_fib = "Brak zbieznosci";
            string rodzaj_lag = "Brak zbieznosci";

            // Metoda ekspansji
            try {
                solution::clear_calls();

                double *przedzial = expansion(ff1T, x0, 1, alpha[j], Nmax);

                a = przedzial[0];
                b = przedzial[1];

                delete[] przedzial;

                f_exp = solution::f_calls;
            } catch (string ex_info) {
                Sout << alpha[j] << ';' << i + 1 << ';' << x0 << ";;;0;;;;Brak zbieznosci"
                     << ";;;;Brak zbieznosci\n";
                continue;
            }

            // Metoda Fibonacciego
            try {
                solution::clear_calls();

                opt_fib = fib(ff1T, a, b, epsilon);
                f_fib = solution::f_calls;

                if (opt_fib.flag == 1) {
                    if (m2d(opt_fib.y) < -0.1)
                        rodzaj_fib = "Globalne";
                    else
                        rodzaj_fib = "Lokalne";
                }
            } catch (string ex_info) {
                f_fib = solution::f_calls;
            }

            // Metoda Lagrange'a
            try {
                solution::clear_calls();

                opt_lag = lag(ff1T, a, b, epsilon, gamma, Nmax);

                f_lag = solution::f_calls;

                if (opt_lag.flag == 1) {
                    if (m2d(opt_lag.y) < -0.1)
                        rodzaj_lag = "Globalne";
                    else
                        rodzaj_lag = "Lokalne";
                }
            } catch (string ex_info) {
                f_lag = solution::f_calls;
            }

            // Zapis wynikow do Tabeli 1
            Sout << alpha[j] << ';' << i + 1 << ';' << x0 << ';' << a << ';' << b << ';' << f_exp << ';';

            if (rodzaj_fib != "Brak zbieznosci")
                Sout << m2d(opt_fib.x) << ';' << m2d(opt_fib.y);
            else
                Sout << ';';

            Sout << ';' << f_fib << ';' << rodzaj_fib << ';';

            if (rodzaj_lag != "Brak zbieznosci")
                Sout << m2d(opt_lag.x) << ';' << m2d(opt_lag.y);
            else
                Sout << ';';

            Sout << ';' << f_lag << ';' << rodzaj_lag << '\n';
        }
    }

    Sout.close();

    // Optymalizacja bez ekspansji
    ofstream Bez("bez_ekspansji_lab1.csv");
    Bez << "metoda;x;y;f_calls;flag\n";

    solution::clear_calls();
    solution opt = fib(ff1T, -100, 100, epsilon);

    Bez << "Fibonacci;" << m2d(opt.x) << ';' << m2d(opt.y) << ';' << solution::f_calls << ';' << opt.flag << '\n';

    ofstream Historia("przedzial_fib_lab1.csv");
    Historia << "iteracja;dlugosc\n";

    for (int i = 0; i < get_len(opt.ud); ++i)
        Historia << i + 1 << ';' << opt.ud(i) << '\n';

    Historia.close();

    solution::clear_calls();
    opt = lag(ff1T, -100, 100, epsilon, gamma, Nmax);

    Bez << "Lagrange;" << m2d(opt.x) << ';' << m2d(opt.y) << ';' << solution::f_calls << ';' << opt.flag << '\n';

    Historia.open("przedzial_lag_lab1.csv");
    Historia << "iteracja;dlugosc\n";

    for (int i = 0; i < get_len(opt.ud); ++i)
        Historia << i + 1 << ';' << opt.ud(i) << '\n';

    Historia.close();
    Bez.close();

    // Problem rzeczywisty - zbiorniki
    ofstream Real("wyniki_zbiorniki_lab1.csv");
    Real << "metoda;DA_cm2;y;f_calls;flag\n";

    solution::clear_calls();
    solution opt_fib = fib(ff1R, 1, 100, epsilon);
    int f_fib = solution::f_calls;

    Real << "Fibonacci;" << m2d(opt_fib.x) << ';' << m2d(opt_fib.y) << ';' << f_fib << ';' << opt_fib.flag << '\n';

    solution::clear_calls();
    solution opt_lag = lag(ff1R, 1, 100, epsilon, gamma, Nmax);
    int f_lag = solution::f_calls;

    Real << "Lagrange;" << m2d(opt_lag.x) << ';' << m2d(opt_lag.y) << ';' << f_lag << ';' << opt_lag.flag << '\n';

    Real.close();

    // Symulacja dla obu metod
    matrix Y0(3, new double[3]{5, 1, 20});

    matrix *Yfib = solve_ode(df1, 0, 1, 2000, Y0, NAN, opt_fib.x);

    matrix *Ylag = solve_ode(df1, 0, 1, 2000, Y0, NAN, opt_lag.x);

    ofstream Sym("symulacja_lab1.csv");

    Sym << "t;VA_fib;VA_lag;VB_fib;VB_lag;TB_fib;TB_lag\n";

    int n = get_len(Yfib[0]);

    for (int i = 0; i < n; ++i) {
        Sym << Yfib[0](i) << ';' << Yfib[1](i, 0) << ';' << Ylag[1](i, 0) << ';' << Yfib[1](i, 1) << ';'
            << Ylag[1](i, 1) << ';' << Yfib[1](i, 2) << ';' << Ylag[1](i, 2) << '\n';
    }

    Sym.close();

    delete[] Yfib;
    delete[] Ylag;

    cout << "Laboratorium 1 zakonczone." << endl;
    cout << "Wyniki zapisano do plikow CSV." << endl;
}


void lab2() {

    // deklaracja parametrow optymalizacji
    // s - poczatkowa dlugosc kroku
    // alphaHJ - wspolczynnik zmniejszania kroku w metodzie hooke'a jeevesa
    // alphaR - wspolczynnik zwiekszania kroku w metodzie rosenbrocka
    // beta - wspolczynnik zmniejszania i odwracania krokuw metodzie rosenbrocka
    // epsilon - dokladnosc zakonczenia optymalizacji
    double s, alphaHJ, alphaR, beta, epsilon;
    int Nmax; // maksymalna liczba wywolan funkcji celu

    // obiekt przechowywujacy wynik optymalizacji
    // opt.x - znaleziony punkt, opt.y - wartosc funkcji celu
    solution opt;
    // x0 - wektor punktu poczatkowego
    // s0 - wektor poczatkowych krokow dla metdoy rosenbrocka
    matrix x0, s0;

    if (1) // funkcja testowa
    {

        s = 0.5; // poczatkowa dlugosc kroku
        alphaHJ = 0.5; // hooke-jeeves: po nieudanym poszukiwaniu krok zmniejsza sie
        alphaR = 2; // rosenbrock: po udanym ruchu krok zwieksza sie dwukrotnie
        beta = 0.5; // rosenbrock: po nieudanym ruchu krok zmniejsza sie o polowe i zmienia znak czyli kierunek
        epsilon = 1e-3; // dokladnosc optymalizacji 0.001
        Nmax = 1000; // limit wywolan funkcji celu
        s0 = matrix(2, 1, s); // utworzenie wektora 2x1 zawierajacego poczatkowe kroki s0=[0.5;0.5]

        // losowanie punktu poczatkowego x0=[x1,x2]
        // rand_mat(2,1) generuje dwie liczby z przedzialu [0,1]
        // po pomnozeniu przez 2 i odjeciu 1 otzrymujemy x1,x2 z [-1,1]
        x0 = 2 * rand_mat(2, 1) - 1;
        cout << x0 << endl << endl;

        // metoda  hooke'a jeevsa
        // ff2T - testowa funkcje celu dwoch zmiennych
        // x0 - punkt startowy, s - dlugosc kroku
        // alphaHJ - wspolczynnik redukcji kroku
        //  epsilon - dokladnosc , Nmax - limit wywolan
        // wynik zostaje zapisany w obiekcie opt
        opt = HJ(ff2T, x0, s, alphaHJ, epsilon, Nmax);
        cout << opt << endl << endl;
        // wyzerowanie licznikow wywolan funkcji celu przed rozpoczeciem metody rosenbrocka
        solution::clear_calls();
        // metoda rosenbrocka dla tej samej funkcji celu i punktu x0
        // s0 - wektor krokow, alphaR - ekspansja, beta - kontrakcja
        // wynik rosenbrocka zastepuje poprzednhi wynik w opt
        opt = Rosen(ff2T, x0, s0, alphaR, beta, epsilon, Nmax);
        cout << opt << endl << endl;
        // wyserowanie
        solution::clear_calls();
    }
    if (0) // ramie robota
    {
        s = 0.5; // poczatkowa dlugosc kroku dla optymalizacji regulatora
        alphaHJ = 0.5; // zmniejszenie kroku o polowe
        alphaR = 2; // podwajanie kroku po udanym ruchu
        beta = 0.5; // zmniejszanie i odwracanie kroku po nieudanym ruchu
        epsilon = 1e-3; // dokladnosc
        Nmax = 1000; // limit wywolan
        x0 = 20 * rand_mat(2, 1); // losowanie poczatkowych wspolczynnikowregulatora x0(0)=k1, x0(1)=k2 oba naleza do
                                  // przedzialo [0,20]

        cout << x0 << endl << endl;
        // optymalizacja refukatora metoda hookea jeevesa
        // ff2r funkcja celu dla modelu ramienia robota
        // szukamy wspolczynnikow k1, k2 minimalizujacych
        // funkcje jakosci sterowania Q(k1,k2)
        opt = HJ(ff2R, x0, s, alphaHJ, epsilon, Nmax);
        cout << opt << endl << endl;
        solution::clear_calls();
        // utworzenie wektora poczatkowych krkow dla rosenbrocka
        // s0=[2,2]
        s0 = matrix(2, 1, s);
        // optymalizacja tego samego regulatora metoda Rosenbrocka
        // obie metody rozpoczynaja obliczenia od tego samego punktu x0
        // rosenbrock moze niezaleznie zzmieniac kroki w obu kierunkach
        opt = Rosen(ff2R, x0, s0, alphaR, beta, epsilon, Nmax);
        cout << opt << endl << endl;
        solution::clear_calls();
    }
    if (1) // test modelu i funkcji celu
    {

        // ustawienie wspolczynnikow regulatora
        // k1=5, k2=5
        // matrix(2,1,5) tworzy wektor [5;5]
        // nie wykonujemy tutaj optymalizacji, tylko test funkcji celu
        opt.x = matrix(2, 1, 5);
        cout << endl << endl;
        // obliczenie i wyswietlenie wartosci funkcji celu Q(5,5)
        // fit_fun(ff2R) wywoluje funkcje celu dla punktu opt.x
        // ff2R przeprowadza symulacje ruchu ramienia robota
        // i oblicza funkcje jakosci sterowania
        // oczekiwany wynik wedlug konspektu okolo 775.229
        cout << opt.fit_fun(ff2R) << endl << endl;
        solution::clear_calls();
    }
}


void lab2_zadanie() {
    // PARAMETRY OPTYMALIZACJI
    const double kroki[3] = {0.1, 0.5, 1.0};
    const double alphaHJ = 0.5;
    const double alphaR = 2.0;
    const double beta = 0.5;
    const double epsilon = 1e-3;
    const int Nmax = 1000;
    const int liczbaProb = 100;
    const double progGlobalny = 1e-2;

    mt19937 generator(random_device{}());
    uniform_real_distribution<double> losuj(-1.0, 1.0);

    // PLIKI WYNIKOWE
    ofstream tabela1("Tabela_1.csv");
    ofstream tabela2("Tabela_2.csv");
    ofstream wykres("Wykres.csv");
    ofstream tabela3("Tabela_3.csv");
    ofstream symulacja("Symulacja.csv");

    if (!tabela1 || !tabela2 || !wykres || !tabela3 || !symulacja)
        throw string("Nie mozna utworzyc plikow CSV");

    tabela1 << "Dlugosc kroku;Lp.;x1(0);x2(0);"
            << "HJ x1*;HJ x2*;HJ y*;HJ f_calls;"
            << "HJ minimum globalne;"
            << "Rosen x1*;Rosen x2*;Rosen y*;"
            << "Rosen f_calls;Rosen minimum globalne\n";

    tabela2 << "Dlugosc kroku;"
            << "HJ srednie x1*;HJ srednie x2*;"
            << "HJ srednie y*;HJ srednie f_calls;"
            << "HJ liczba minimow globalnych;"
            << "Rosen srednie x1*;Rosen srednie x2*;"
            << "Rosen srednie y*;Rosen srednie f_calls;"
            << "Rosen liczba minimow globalnych\n";

    // STRUKTURA DO OBLICZANIA SREDNICH
    struct Statystyki {
        double x1 = 0;
        double x2 = 0;
        double y = 0;
        double calls = 0;
        int globalne = 0;

        void dodaj(const solution &opt, int liczbaWywolan) {
            if (opt.flag == 1 && isfinite(m2d(opt.y)) && m2d(opt.y) < 1e-2) {
                x1 += opt.x(0);
                x2 += opt.x(1);
                y += m2d(opt.y);
                calls += liczbaWywolan;
                ++globalne;
            }
        }

        void zapisz(ofstream &out) const {
            if (globalne == 0) {
                out << ";;;;;";
            } else {
                out << ';' << x1 / globalne << ';' << x2 / globalne << ';' << y / globalne << ';' << calls / globalne
                    << ';' << globalne;
            }
        }
    };

    matrix historiaHJ, historiaR;
    bool zapisanoHistorie = false;

    // ==========================================
    // CZESC 1: TESTOWA FUNKCJA CELU
    // ==========================================

    for (double s: kroki) {
        Statystyki statHJ, statR;

        for (int nr = 1; nr <= liczbaProb; ++nr) {
            // Losowy punkt startowy z [-1,1] x [-1,1]
            matrix x0(2, 1);
            x0(0) = losuj(generator);
            x0(1) = losuj(generator);

            // Wektor krokow dla Rosenbrocka
            matrix s0(2, 1, s);

            solution wynikHJ, wynikR;
            int callsHJ = 0, callsR = 0;
            bool okHJ = false, okR = false;

            // METODA HOOKE'A-JEEVESA
            try {
                solution::clear_calls();

                wynikHJ = HJ(ff2T, x0, s, alphaHJ, epsilon, Nmax);

                callsHJ = solution::f_calls;
                okHJ = true;
                statHJ.dodaj(wynikHJ, callsHJ);
            } catch (const string &blad) {
                callsHJ = solution::f_calls;
                cerr << "HJ: proba " << nr << ": " << blad << '\n';
            }

            // METODA ROSENBROCKA
            try {
                solution::clear_calls();

                wynikR = Rosen(ff2T, x0, s0, alphaR, beta, epsilon, Nmax);

                callsR = solution::f_calls;
                okR = true;
                statR.dodaj(wynikR, callsR);
            } catch (const string &blad) {
                callsR = solution::f_calls;
                cerr << "Rosen: proba " << nr << ": " << blad << '\n';
            }

            // ZAPIS DO TABELI 1
            tabela1 << s << ';' << nr << ';' << x0(0) << ';' << x0(1) << ';';

            if (okHJ) {
                tabela1 << wynikHJ.x(0) << ';' << wynikHJ.x(1) << ';' << m2d(wynikHJ.y) << ';' << callsHJ << ';'
                        << (wynikHJ.flag == 1 && m2d(wynikHJ.y) < progGlobalny ? "TAK" : "NIE");
            } else {
                tabela1 << ";;;" << callsHJ << ";NIE";
            }

            tabela1 << ';';

            if (okR) {
                tabela1 << wynikR.x(0) << ';' << wynikR.x(1) << ';' << m2d(wynikR.y) << ';' << callsR << ';'
                        << (wynikR.flag == 1 && m2d(wynikR.y) < progGlobalny ? "TAK" : "NIE");
            } else {
                tabela1 << ";;;" << callsR << ";NIE";
            }

            tabela1 << '\n';

            // Historia dla jednego wybranego przypadku
            // Wybieramy pierwsza probe dla s = 0.5
            if (!zapisanoHistorie && s == 0.5 && okHJ && okR) {
                historiaHJ = wynikHJ.ud;
                historiaR = wynikR.ud;
                zapisanoHistorie = true;
            }
        }

        // ZAPIS SREDNICH DO TABELI 2
        tabela2 << s;
        statHJ.zapisz(tabela2);
        statR.zapisz(tabela2);
        tabela2 << '\n';

        cout << "Wykonano 100 prob dla s = " << s << '\n';
    }

    // ==========================================
    // CZESC 2: DANE DO WYKRESU POZIOMICOWEGO
    // ==========================================

    wykres << "Nr iteracji;HJ x1;HJ x2;"
           << "Rosen x1;Rosen x2\n";

    if (zapisanoHistorie) {
        int nHJ = get_size(historiaHJ)[0];
        int nR = get_size(historiaR)[0];
        int n = max(nHJ, nR);

        for (int i = 0; i < n; ++i) {
            wykres << i;

            if (i < nHJ) {
                wykres << ';' << historiaHJ(i, 0) << ';' << historiaHJ(i, 1);
            } else {
                wykres << ";;";
            }

            if (i < nR) {
                wykres << ';' << historiaR(i, 0) << ';' << historiaR(i, 1);
            } else {
                wykres << ";;";
            }

            wykres << '\n';
        }
    }

    // ==========================================
    // CZESC 3: PROBLEM RZECZYWISTY - RAMIE ROBOTA
    // ==========================================

    const double krokRobota = 0.5;

    // Losowy punkt startowy k1,k2 z [0,20]
    matrix x0R = 20.0 * rand_mat(2, 1);
    matrix s0R(2, 1, krokRobota);

    solution optHJ, optR;

    // Optymalizacja metoda Hooke'a-Jeevesa
    solution::clear_calls();

    optHJ = HJ(ff2R, x0R, krokRobota, alphaHJ, epsilon, Nmax);

    int realCallsHJ = solution::f_calls;

    // Optymalizacja metoda Rosenbrocka
    solution::clear_calls();

    optR = Rosen(ff2R, x0R, s0R, alphaR, beta, epsilon, Nmax);

    int realCallsR = solution::f_calls;

    // TABELA 3
    tabela3 << "Dlugosc kroku;HJ k1*;HJ k2*;"
            << "HJ Q*;HJ f_calls;"
            << "Rosen k1*;Rosen k2*;"
            << "Rosen Q*;Rosen f_calls\n";

    tabela3 << krokRobota << ';' << optHJ.x(0) << ';' << optHJ.x(1) << ';' << m2d(optHJ.y) << ';' << realCallsHJ << ';'
            << optR.x(0) << ';' << optR.x(1) << ';' << m2d(optR.y) << ';' << realCallsR << '\n';

    // ==========================================
    // CZESC 4: SYMULACJA RAMIENIA ROBOTA
    // ==========================================

    // Warunki poczatkowe:
    // alfa(0) = 0, omega(0) = 0
    matrix Y0(2, 1);

    // Wartosc zadana: alfa = 3.14, omega = 0
    matrix Yref(2, new double[2]{3.14, 0.0});

    // Symulacja dla optymalnych parametrow HJ
    matrix *Yhj = solve_ode(df2, 0.0, 0.1, 100.0, Y0, Yref, optHJ.x);

    // Symulacja dla optymalnych parametrow Rosen
    matrix *Yr = solve_ode(df2, 0.0, 0.1, 100.0, Y0, Yref, optR.x);

    symulacja << "t;HJ alfa;HJ omega;"
              << "Rosen alfa;Rosen omega\n";

    int liczbaWierszy = get_len(Yhj[0]);

    for (int i = 0; i < liczbaWierszy; ++i) {
        symulacja << Yhj[0](i) << ';' << Yhj[1](i, 0) << ';' << Yhj[1](i, 1) << ';' << Yr[1](i, 0) << ';' << Yr[1](i, 1)
                  << '\n';
    }

    delete[] Yhj;
    delete[] Yr;

    cout << "\nZapisano pliki:\n";
    cout << "Tabela_1.csv\n";
    cout << "Tabela_2.csv\n";
    cout << "Wykres.csv\n";
    cout << "Tabela_3.csv\n";
    cout << "Symulacja.csv\n";
}


void lab3() {
    const double epsilon = 1e-4;
    const int Nmax = 10000;
    const double tol = 1e-3;

    cout << std::fixed << std::setprecision(8);

    // 1. Funkcja testowa. Obie metody startuj? z (2, 2).
    cout << "\n=== 1. Funkcja testowa ===\n";

    matrix x0(2, 1);
    x0(0) = 2.0;
    x0(1) = 2.0;

    auto pokaz_test = [&](const char *metoda, const solution &opt, double a, int calls) {
        const double x1 = opt.x(0);
        const double x2 = opt.x(1);
        const double r = norm(opt.x);
        const double f = (r == 0.0) ? 1.0 : std::sin(r) / r;

        const double r_ref = std::min(a, 4.49340946);
        const double f_ref = std::sin(r_ref) / r_ref;

        const double naruszenie = std::max({0.0, 1.0 - x1, 1.0 - x2, r - a});

        const bool ok = opt.flag == 1 && calls <= Nmax && std::abs(r - r_ref) <= tol && std::abs(f - f_ref) <= tol &&
                        naruszenie <= tol;

        cout << metoda << " | x1 = " << x1 << " | x2 = " << x2 << " | r = " << r << " | f bez kary = " << f
             << " | naruszenie = " << naruszenie << " | flaga = " << opt.flag << " | wywolania = " << calls << " | "
             << (ok ? "OK" : "SPRAWDZ") << '\n';
    };

    for (double a: {4.0, 4.4934, 5.0}) {
        cout << "\na = " << a << '\n';

        solution::clear_calls();
        solution ex = pen(ff3Ta, x0, 1.0, 2.0, epsilon, Nmax, a);
        pokaz_test("Kara zewnetrzna ", ex, a, solution::f_calls);

        solution::clear_calls();
        solution in = pen(ff3Tb, x0, 10.0, 0.5, epsilon, Nmax, a);
        pokaz_test("Kara wewnetrzna ", in, a, solution::f_calls);
    }

    // Ten sam odczyt trajektorii dla testu modelu i wyniku optymalizacji.
    auto symuluj = [](double vx0, double omega, double &x50, double &xend) {
        double init[4] = {0.0, vx0, 100.0, 0.0};
        matrix Y0(4, init);
        matrix *Y = solve_ode(df3, 0.0, 0.01, 7.0, Y0, NAN, omega);

        x50 = lab3_x_at_height(Y, 50.0);
        xend = lab3_x_at_height(Y, 0.0);

        delete[] Y;
    };

    // 2. Lot kontrolny z konspektu, bez optymalizacji.
    cout << "\n=== 2. Lot kontrolny: vx0 = 5, omega = 10 ===\n";

    double x50, xend;
    symuluj(5.0, 10.0, x50, xend);

    const bool model_ok = std::abs(x50 - 21.59) < 0.05 && std::abs(xend - 41.41) < 0.05;

    cout << "x50  = " << x50 << " m (oczekiwane ok. 21.59)\n";
    cout << "xend = " << xend << " m (oczekiwane ok. 41.41)\n";
    cout << (model_ok ? "OK\n" : "SPRAWDZ MODEL LUB ODCZYT TRAJEKTORII\n");

    if (!model_ok)
        return;

    // 3. Jedna optymalizacja rzutu ze sta?ego startu (0, 0).
    cout << "\n=== 3. Optymalizacja rzutu ===\n";

    matrix start_rzutu(2, 1, 0.0);

    solution::clear_calls();
    solution opt = pen(ff3R, start_rzutu, 1.0, 2.0, epsilon, Nmax);
    const int calls = solution::f_calls;

    const double vx0 = opt.x(0);
    const double omega = opt.x(1);
    symuluj(vx0, omega, x50, xend);

    cout << "vx0   = " << vx0 << " m/s\n";
    cout << "omega = " << omega << " rad/s\n";
    cout << "x50   = " << x50 << " m\n";
    cout << "xend  = " << xend << " m\n";
    cout << "Flaga = " << opt.flag << '\n';
    cout << "Wywolania funkcji celu = " << calls << '\n';

    if (!std::isfinite(x50) || !std::isfinite(xend)) {
        cout << "SPRAWDZ: nie odczytano obu przeciec trajektorii.\n";
        return;
    }

    const double naruszenie = std::max({0.0, std::abs(vx0) - 10.0, std::abs(omega) - 10.0, 3.0 - x50, x50 - 7.0});

    cout << "Maksymalne naruszenie ograniczen = " << naruszenie << '\n';

    if (opt.flag != 1 || calls > Nmax)
        cout << "SPRAWDZ: optymalizacja nie zakonczyla sie poprawnie.\n";
    else if (naruszenie == 0.0)
        cout << "OK: ograniczenia spelnione.\n";
    else if (naruszenie <= tol)
        cout << "Blisko granicy, ale punkt nie jest scisle dopuszczalny.\n";
    else
        cout << "SPRAWDZ: ograniczenia sa naruszone.\n";
}

void lab4() {}

void lab5() {}

void lab6() {}
