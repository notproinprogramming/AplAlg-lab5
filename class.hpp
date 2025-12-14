#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

class Vector {
    private:
        vector<double> data;

    public:
        Vector(int n = 0)
            : data(n, 0.0) {}

        int size() const { return data.size(); }

        double &operator[](int i) { return data[i]; }

        const double &operator[](int i) const { return data[i]; }

        void input() {
            for (double &x : data)
                cin >> x;
        }

        void print() const {
            for (double x : data)
                cout << x << " ";
            cout << endl;
        }
};

class Matrix {
    private:
        int n;
        vector<vector<double>> a;

    public:
        Matrix(int size = 0)
            : n(size),
              a(size, vector<double>(size, 0.0)) {}

        int size() const { return n; }

        vector<double> &operator[](int i) { return a[i]; }

        const vector<double> &operator[](int i) const { return a[i]; }

        int Getn() { return n; }

        void input() {
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    cin >> a[i][j];
        }

        void print() const {
            for (int i = 0; i < n; ++i) {
                cout << "|";
                for (int j = 0; j < n; ++j)
                    cout << a[i][j] << "\t";
                cout << "|" << endl;
            }
        }

        Matrix operator+(const Matrix &other) const {
            if (n != other.n)
                throw runtime_error("Розміри матриць не співпадають");

            Matrix result(n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    result[i][j] = a[i][j] + other[i][j];
            return result;
        }

        Matrix operator-(const Matrix &other) const {
            if (n != other.n)
                throw runtime_error("Розміри матриць не співпадають");

            Matrix result(n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    result[i][j] = a[i][j] - other[i][j];
            return result;
        }

        Matrix operator*(const Matrix &other) const {
            if (n != other.n)
                throw runtime_error("Розміри матриць не співпадають");

            Matrix result(n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        result[i][j] += a[i][k] * other[k][j];
            return result;
        }

        Vector operator*(const Vector &v) const {
            if (n != v.size())
                throw runtime_error("Розмір матриці та вектора не узгоджений");

            Vector result(n);
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    result[i] += a[i][j] * v[j];
            return result;
        }

        void LUP_decompose(Matrix &L, Matrix &U, vector<int> &P) const {
            const double EPS = 1e-12;

            U = *this;
            L = Matrix(n);
            P.resize(n);

            for (int i = 0; i < n; i++) {
                P[i] = i;
                L[i][i] = 1.0;
            }

            for (int k = 0; k < n; k++) {
                double max_val = 0.0;
                int pivot = k;

                for (int i = k; i < n; i++) {
                    if (abs(U[i][k]) > max_val) {
                        max_val = abs(U[i][k]);
                        pivot = i;
                    }
                }

                if (max_val < EPS)
                    throw runtime_error("Матриця вироджена");

                swap(U[k], U[pivot]);
                swap(P[k], P[pivot]);

                for (int i = 0; i < k; i++)
                    swap(L[k][i], L[pivot][i]);

                for (int i = k + 1; i < n; i++) {
                    L[i][k] = U[i][k] / U[k][k];
                    for (int j = k; j < n; j++)
                        U[i][j] -= L[i][k] * U[k][j];
                }
            }
        }
};
void load_test_system(Matrix &A, Vector &b) {
    A = Matrix(6);
    b = Vector(6);

    double a[6][6] = {{2, -1, 1, 3, -1, 2}, {1, 3, -2, 1, 2, -1},
                      {3, 1, 2, -1, 1, 1},  {1, -2, 1, 4, 1, 3},
                      {2, 1, -1, 1, 5, -2}, {1, 1, 1, 1, 1, 1}};

    double rhs[6] = {14, 4, 15, 20, 9, 21};

    for (int i = 0; i < 6; i++) {
        for (int j = 0; j < 6; j++)
            A[i][j] = a[i][j];
        b[i] = rhs[i];
    }
}

class LinearSystem {
    private:
        Matrix A;
        Vector b;

    public:
        LinearSystem(const Matrix &A_, const Vector &b_)
            : A(A_),
              b(b_) {
            if (A.Getn() != b.size())
                throw runtime_error("Невірні розміри СЛАР");
        }

        Vector solve_LUP() {
            int n = A.Getn();
            Matrix L(n), U(n);
            vector<int> P;

            A.LUP_decompose(L, U, P);

            Vector y(n);
            for (int i = 0; i < n; i++) {
                y[i] = b[P[i]];
                for (int j = 0; j < i; j++)
                    y[i] -= L[i][j] * y[j];
            }

            Vector x(n);
            for (int i = n - 1; i >= 0; i--) {
                x[i] = y[i];
                for (int j = i + 1; j < n; j++)
                    x[i] -= U[i][j] * x[j];
                x[i] /= U[i][i];
            }

            return x;
        }
};
