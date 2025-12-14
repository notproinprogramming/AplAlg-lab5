#include "class.hpp"

int main() {
    /* int n;
     cout << "Введіть розмірність матриці: ";
     cin >> n;

     Matrix A(n), B(n);
     Vector x(n);

     cout << "Введіть матрицю A:\n";
     A.input();

     cout << "Введіть матрицю B:\n";
     B.input();

     cout << "Введіть вектор x:\n";
     x.input();

     cout << "\nA + B:\n";
     (A + B).print();

     cout << "\nA - B:\n";
     (A - B).print();

     cout << "\nA * B:\n";
     (A * B).print();

     cout << "\nA * x:\n";
     (A * x).print();
 */

    Matrix A;
    Vector b;
    load_test_system(A, b);

    LinearSystem system(A, b);
    Vector x = system.solve_LUP();

    cout << "\nРозв'язок:\n";
    x.print();
    return 0;
}
