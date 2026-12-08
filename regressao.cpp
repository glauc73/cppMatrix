#include "cppMatrix.hpp"
#include <cmath>
#include <cstdint>
#include <sys/types.h>
#include <iostream>
#include <vector>
using namespace std;

typedef double (*fn_t)(double);

Matrix<double> lsq_fit(Matrix<double> &x, Matrix<double> &y, vector<fn_t> &g) {
    int n = x.rows(), p = g.size();
    Matrix<double> A(n, p);

    for(int i = 0; i < n; i++)
        for(int j = 0; j < p; j++)
            A[i][j] = g[j](*x[i]);

    Matrix<double> At = ~A, G = At * A;
    Matrix<double> R = (G | At*y).rref();
    return R.getCol(p);
}

int main() {
    ios_base::sync_with_stdio(false);
    cin.tie(NULL);
    int n;
    
    vector<fn_t> g = {
        [](double){return 1.0;},
        [](double x){return x;},
        [](double x){return x*x;},
    };

    int p = g.size();
    cin >> n;
    Matrix<double> x(n, 1), y(n, 1);
    for(int i = 0; i < n; i++) cin >> *x[i];
    for(int i = 0; i < n; i++) cin >> *y[i];

    Matrix<double> c = lsq_fit(x, y, g);
    c.print();
    return 0;
}
