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
            A(i, j) = g[j](x(i));

    Matrix<double> At = ~A, G = At * A;
    Matrix<double> R = (G | At*y).rref();
    return R.getCol(p);
}

typedef struct Matrix<double> cMatrix;

int main() {
 /*   int n;
    
    vector<fn_t> g = {
        [](double){return 1.0;},
        [](double x){return x;},
        [](double x){return x*x;},
    };

    int p = g.size();
    cin >> n;
    cMatrix x(n, 1), y(n, 1);
    cin >> x;
    cin >> y;

    cMatrix c = lsq_fit(x, y, g);
    cout << c;
*/

    cMatrix A = {
    {1, 2, 3, 17},
    {2, 4, 6, 1},
    {7, 9, 10, 2},
        {2, 4, 8, 8}
    };

    cMatrix K = {
        {1, 1, 1},
        {1, 1, 1},
        {1, 1, 1}
    };
    K /= 9.0;

    cout << A.conv(K, PAD_REFLECT) << endl;
    return 0;
}
