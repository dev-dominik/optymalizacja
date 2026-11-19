#pragma once

#include "ode_solver.h"

double lab3_x_at_height(const matrix *Y, double height);

matrix ff0T(matrix, matrix = NAN, matrix = NAN);
matrix ff0R(matrix, matrix = NAN, matrix = NAN);
matrix df0(double, matrix, matrix = NAN, matrix = NAN);

matrix ff1T(matrix, matrix = NAN, matrix = NAN);
matrix ff1R(matrix, matrix = NAN, matrix = NAN);
matrix df1(double, matrix, matrix = NAN, matrix = NAN);

matrix ff2T(matrix, matrix = NAN, matrix = NAN);
matrix ff2R(matrix, matrix = NAN, matrix = NAN);
matrix df2(double, matrix, matrix = NAN, matrix = NAN);

// funkcja testowa z zewnetrzna funkcja kary
matrix ff3Ta(matrix, matrix = NAN, matrix = NAN);
// funkcja testowa z wewnetrzna funkcja kary
matrix ff3Tb(matrix, matrix = NAN, matrix = NAN);
// funkcja celu dla problemu lotu pilki
matrix ff3R(matrix, matrix = NAN, matrix = NAN);
// uklad rownan rozniczkowych opisujacy ruch pilki
matrix df3(double, matrix, matrix = NAN, matrix = NAN);
