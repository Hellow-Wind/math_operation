#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>

using Matrix = std::vector<std::vector<double>>;
using Vector = std::vector<double>;

void printAugumentedMatrix(const Matrix& A, const Vector& b){
    const int n = static_cast<int>(A.size());
    for(int i=0;i<n;++i){
        std::cout << '[';
        for(int j=0;j<n;++j){
            std::cout << std::setw(8) << std::setprecision(4) << std::fixed << A[i][j] << ' ';
        }
        std::cout << '|' << std::setw(8) << b[i] << "]\n";
    }
}

void printVector(const Vector& x){
    const int n = static_cast<int>(x.size());
    std::cout << '[';
    for(int i=0;i<n;++i){
        std::cout << std::setw(8) << std::setprecision(4) << std::fixed << x[i] << ' ';
    }
    std::cout << "]\n";
}

void partialPivoting(Matrix& A, Vector& b, int k){
    const int n = static_cast<int>(A.size());
    int pivotRow = k;
    for(int i=k+1;i<n;++i){
        if(std::fabs(A[i][k]) > std::fabs(A[pivotRow][k])){
            pivotRow = i;
        }
    }
    if(pivotRow != k){
        std::swap(A[k], A[pivotRow]);
        std::swap(b[k], b[pivotRow]);
    }
}

void forwardElimination(Matrix& A, Vector& b){
    const int n = static_cast<int>(A.size());
    for(int k=0;k<n-1;++k){
        partialPivoting(A,b,k);

        if(std::fabs(A[k][k]) < 1e-12){
            throw std::runtime_error("矩阵没有唯一解喵");
        }

        for(int i=k+1;i<n;++i){
            double factor = A[i][k] / A[k][k];
            A[i][k] = 0.0;
            for(int j=k+1;j<n;++j){
                A[i][j] -= factor * A[k][j];
            }
            b[i] -= factor * b[k];
        }
    }
}

Vector backSubstitution(const Matrix& A, const Vector& b){
    const int n = static_cast<int>(A.size());
    Vector x(n, 0.0);
    for(int i=n-1;i>=0;--i){
        double sum = b[i];
        for(int j=i+1;j<n;++j){
            sum -= A[i][j] * x[j];
        }
        x[i] = sum / A[i][i];
    }
    return x;
}

int main(){
    Matrix A = {
        {  2.0,  1.0, -1.0 },
        { -3.0, -1.0,  2.0 },
        { -2.0,  1.0,  2.0 }
    };

    Vector b = { 8.0, -11.0, -3.0 };

    printAugumentedMatrix(A, b);
    
    forwardElimination(A, b);

    printAugumentedMatrix(A, b);

    Vector x = backSubstitution(A, b);

    std::cout << "解向量 x = ";
    printVector(x);

    return 0;
}