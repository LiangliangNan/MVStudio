/////////////////////////////////////////////////////////////////////////////////
////
////  Linear algebra operations for the sba package
////
////  This file replaces the original sba_lapack.c, which needed LAPACK. The
////  functions keep the same names and arguments, but use Eigen instead.
////
////  The matrices that handle the camera pose are symmetric, so the functions
////  that work on a single matrix use and fill its lower triangle only, in
////  row-major order.
////
///////////////////////////////////////////////////////////////////////////////////

#include "sba.h"

#include <Eigen/Dense>

#include <cmath>
#include <cstdio>
#include <vector>


namespace {

    using Matrix = Eigen::MatrixXd;
    using Vector = Eigen::VectorXd;

    // Copies the matrix A into an Eigen matrix. A is m x m, row-major when
    // 'iscolmaj' is false and column-major otherwise.
    Matrix read_matrix(const double* A, int m, bool iscolmaj) {
        if (iscolmaj)
            return Eigen::Map<const Matrix>(A, m, m);

        Matrix M(m, m);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j)
                M(i, j) = A[i * m + j];
        return M;
    }

    // Writes the lower triangle of M into A (row-major). A is symmetric, so the
    // upper triangle keeps its previous values.
    void write_lower_triangle(double* A, int m, const Matrix& M) {
        for (int i = 0; i < m; ++i)
            for (int j = 0; j <= i; ++j)
                A[i * m + j] = M(i, j);
    }

    Vector read_vector(const double* B, int m) {
        Vector b(m);
        for (int i = 0; i < m; ++i)
            b[i] = B[i];
        return b;
    }

    void write_vector(double* x, const Vector& v, int m) {
        for (int i = 0; i < m; ++i)
            x[i] = v[i];
    }

    // Runs one of the Eigen decompositions and writes its solution into x.
    template <class Decomposition>
    int solve_with(const Matrix& M, const double* B, double* x, int m) {
        Decomposition decomposition(M);
        const Vector solution = decomposition.solve(read_vector(B, m));
        if (!solution.allFinite())
            return 0;

        write_vector(x, solution, m);
        return 1;
    }

    int invert(const double* A, int m, bool lower_only) {
        // Like dsytrf with "L" on a column-major copy: the valid part of A is the upper
        // triangle of the row-major matrix, and the result goes to its lower triangle.
        const Matrix M = read_matrix(A, m, false);
        const Matrix inverse = M.selfadjointView<Eigen::Upper>().ldlt()
                                   .solve(Matrix::Identity(m, m));
        if (!inverse.allFinite())
            return 0;

        if (lower_only)
            write_lower_triangle(const_cast<double*>(A), m, inverse);
        else {
            for (int i = 0; i < m; ++i)
                for (int j = 0; j < m; ++j)
                    const_cast<double*>(A)[i * m + j] = inverse(i, j);
        }
        return 1;
    }

} // namespace


// Solution of A x = b, with A symmetric and b a column vector.
int sba_Axb_QR(double *A, double *B, double *x, int m, int iscolmaj)
{
    if (A == nullptr)
        return 1;
    return solve_with<Eigen::HouseholderQR<Matrix>>(read_matrix(A, m, iscolmaj != 0), B, x, m);
}


int sba_Axb_QRnoQ(double *A, double *B, double *x, int m, int iscolmaj)
{
    // The same solution: Eigen does not compute Q when it is not needed.
    return sba_Axb_QR(A, B, x, m, iscolmaj);
}


int sba_Axb_Chol(double *A, double *B, double *x, int m, int iscolmaj)
{
    if (A == nullptr)
        return 1;
    // LAPACK dpotrf with "U" on a column-major copy reads the lower triangle of the
    // row-major matrix.
    const Matrix M = read_matrix(A, m, iscolmaj != 0);
    return solve_with<Eigen::LLT<Matrix>>(Matrix(M.selfadjointView<Eigen::Lower>()), B, x, m);
}


int sba_Axb_LU(double *A, double *B, double *x, int m, int iscolmaj)
{
    if (A == nullptr)
        return 1;
    return solve_with<Eigen::PartialPivLU<Matrix>>(read_matrix(A, m, iscolmaj != 0), B, x, m);
}


int sba_Axb_SVD(double *A, double *B, double *x, int m, int iscolmaj)
{
    if (A == nullptr)
        return 1;
    return solve_with<Eigen::JacobiSVD<Matrix>>(read_matrix(A, m, iscolmaj != 0), B, x, m);
}


// Bunch-Kaufman: the symmetric indefinite decomposition.
int sba_Axb_BK(double *A, double *B, double *x, int m, int iscolmaj)
{
    if (A == nullptr)
        return 1;
    return solve_with<Eigen::LDLT<Matrix>>(read_matrix(A, m, iscolmaj != 0), B, x, m);
}


// Conjugate gradient with the Jacobi preconditioner. A is symmetric, row-major.
// Returns the number of iterations, or 0 if the method does not converge.
int sba_Axb_CG(double *A, double *B, double *x, int m, int niter, double eps, int prec, int iscolmaj)
{
    if (A == nullptr)
        return 1;

    const Matrix M = read_matrix(A, m, iscolmaj != 0);
    const Vector b = read_vector(B, m);

    Vector diag(m);
    for (int i = 0; i < m; ++i)
        diag[i] = (prec && M(i, i) != 0.0) ? 1.0 / M(i, i) : 1.0;

    Vector solution = Vector::Zero(m);
    Vector r = b;
    Vector z = diag.cwiseProduct(r);
    Vector p = z;
    double rz = r.dot(z);
    const double tolerance = eps * b.norm();

    for (int iter = 0; iter < niter; ++iter) {
        const Vector Ap = M * p;
        const double pAp = p.dot(Ap);
        if (!(std::abs(pAp) > 0.0))
            return iter;

        const double alpha = rz / pAp;
        solution += alpha * p;
        r -= alpha * Ap;
        if (r.norm() <= tolerance) {
            write_vector(x, solution, m);
            return iter + 1;
        }

        z = diag.cwiseProduct(r);
        const double rz_new = r.dot(z);
        p = z + (rz_new / rz) * p;
        rz = rz_new;
    }

    return 0;
}


// Inverts the symmetric matrix A in place; fills the lower triangle.
int sba_symat_invert_LU(double *A, int m)
{
    if (A == nullptr)
        return 1;
    return invert(A, m, true);
}


int sba_symat_invert_Chol(double *A, int m)
{
    if (A == nullptr)
        return 1;
    return invert(A, m, true);
}


int sba_symat_invert_BK(double *A, int m)
{
    if (A == nullptr)
        return 1;
    return invert(A, m, true);
}


// Returns B with B^T B = A^-1, where A is symmetric and B is upper triangular,
// both m x m and row-major. The lower triangle of B is set to zero.
int sba_mat_cholinv(double *A, double *B, int m)
{
    if (A == nullptr)
        return 1;

    // LAPACK dpotf2 with "U" on a column-major copy reads the lower triangle of the
    // row-major matrix.
    const Matrix M = read_matrix(A, m, false);

    Eigen::LLT<Matrix> llt(Matrix(M.selfadjointView<Eigen::Lower>()));
    if (llt.info() != Eigen::Success) {
        std::fprintf(stderr, "sba_mat_cholinv(): A is not positive definite\n");
        return 0;
    }

    const Matrix inverse = llt.solve(Matrix::Identity(m, m));

    Eigen::LLT<Matrix> inverse_llt(Matrix(inverse.selfadjointView<Eigen::Lower>()));
    if (inverse_llt.info() != Eigen::Success) {
        std::fprintf(stderr, "sba_mat_cholinv(): the inverse is not positive definite\n");
        return 0;
    }

    const Matrix upper = inverse_llt.matrixU();
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < m; ++j)
            B[i * m + j] = (j >= i) ? upper(i, j) : 0.0;
    }

    return 1;
}
