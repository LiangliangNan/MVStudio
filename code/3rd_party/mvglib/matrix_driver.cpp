#include <Eigen/Dense>
#include <cstdio>

extern "C" {

    void dgelsy_driver(double *A, double *b, double *x, int m, int n, int nrhs) {
        using namespace Eigen;

        if (m < n) {
            printf("Error: driver now only works when m >= n\n");
            return;
        }

        // Map row-major inputs
        Map<Matrix<double, Dynamic, Dynamic, RowMajor>> matA(A, m, n);
        Map<Matrix<double, Dynamic, Dynamic, RowMajor>> matB(b, m, nrhs);

        // Column-pivoted QR, equivalent to dgelsy
        ColPivHouseholderQR<MatrixXd> qr(matA);

        // Solve
        MatrixXd matX = qr.solve(matB);   // n x nrhs

        // Optional rank check, as LAPACK returns it
        int rank = qr.rank();
        // printf("Rank = %d\n", rank);

        // Copy to output x (row-major n x nrhs)
        for (int i = 0; i < n; i++)
            for (int j = 0; j < nrhs; j++)
                x[i * nrhs + j] = matX(i, j);
    }

    void matrix_invert(int n, double *A, double *Ainv) {
        using namespace Eigen;

        assert(A != nullptr);
        assert(Ainv != nullptr);

        Map<Matrix<double, Dynamic, Dynamic, RowMajor>> matA(A, n, n);

        // LU factorization (partial pivoting)
        PartialPivLU<MatrixXd> lu(matA);

        // Invert directly, without an invertibility check
        MatrixXd matInv = lu.inverse();

        // Copy to output
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                Ainv[i * n + j] = matInv(i, j);
    }

    int dgeev_driver(int n, double *A, double *evec, double *eval) {
        using namespace Eigen;

        assert(A != nullptr);
        assert(evec != nullptr);
        assert(eval != nullptr);

        // Map row-major input
        Map<Matrix<double, Dynamic, Dynamic, RowMajor>> matA(A, n, n);

        // Keep the original NaN check
        for (int i = 0; i < n * n; i++) {
            if (A[i] != A[i]) {
                printf("[dgeev_driver] Error: nan encountered\n");
                return 0;
            }
        }

        // EigenSolver, equivalent to dgeev
        EigenSolver<MatrixXd> es(matA, /* computeEigenvectors = */ true);

        // Eigen reports failure through info()
        if (es.info() != Success) {
            printf("[dgeev_driver] Eigen decomposition failed\n");
            return 0;
        }

        VectorXcd eigenvalues = es.eigenvalues();     // complex
        MatrixXcd eigenvectors = es.eigenvectors();   // complex

        int count = 0;

        for (int i = 0; i < n; i++) {
            std::complex<double> lambda = eigenvalues(i);

            // Same test as wi[i] == 0
            if (std::abs(lambda.imag()) < 1e-12) {
                eval[count] = lambda.real();

                // Take the matching eigenvector, real part
                for (int j = 0; j < n; j++) {
                    evec[count * n + j] = eigenvectors(j, i).real();
                }

                count++;
            }
        }

        return count;
    }


    void dgerqf_driver(int m, int n, double *A, double *R, double *Q)
    {
        using namespace Eigen;

        assert(A != nullptr);
        assert(R != nullptr);
        assert(Q != nullptr);

        // Map row-major input
        Map<Matrix<double, Dynamic, Dynamic, RowMajor>> matA(A, m, n);

        // =========================
        // Step 1: QR of A^T
        // =========================
        MatrixXd AT = matA.transpose();   // n x m

        HouseholderQR<MatrixXd> qr(AT);

        // Q_t (n x n)
        MatrixXd Qt = qr.householderQ();

        // R_t (n x m), upper triangle only
        MatrixXd Rt = qr.matrixQR().topRows(n)
                            .template triangularView<Upper>();

        // =========================
        // Step 2: build R = Rt^T
        // =========================
        MatrixXd Rmat = Rt.transpose();   // m x n

        // Keep R upper triangular, as the original code does
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < n; j++) {
                if (j < i)
                    R[i * n + j] = 0.0;
                else
                    R[i * n + j] = Rmat(i, j);
            }
        }

        // =========================
        // Step 3: build Q = Qt^T
        // =========================
        MatrixXd Qmat = Qt.transpose();   // n x n

        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                Q[i * n + j] = Qmat(i, j);
            }
        }

        // =========================
        // Optional numeric check; enable it when debugging
        // =========================
        /*
        MatrixXd Rm = Map<Matrix<double, Dynamic, Dynamic, RowMajor>>(R, m, n);
        MatrixXd Qm = Map<Matrix<double, Dynamic, Dynamic, RowMajor>>(Q, n, n);
        double err = (Rm * Qm - matA).norm();
        printf("RQ error = %e\n", err);
        */
    }


    int dgesvd_driver(int m, int n, double *A, double *U, double *S, double *VT)
    {
        using namespace Eigen;

        Map<Matrix<double, Dynamic, Dynamic, RowMajor>> matA(A, m, n);

        JacobiSVD<MatrixXd> svd(matA, ComputeFullU | ComputeFullV);

        VectorXd sing_vals = svd.singularValues();
        MatrixXd Ue = svd.matrixU();  // m x m
        MatrixXd Ve = svd.matrixV();  // n x n

        int k = std::min(m, n);
        for (int i = 0; i < k; i++) {
            S[i] = sing_vals(i);
        }

        // Keep the original interface: U = Ue
        // U = Ue
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++) {
                U[i * m + j] = Ue(i, j);
            }
        }

        // VT = V^T
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                VT[i * n + j] = Ve(j, i);
            }
        }

        return 1;
    }

    void dgesv_driver(int n, double *A, double *b, double *x) {
        assert(A && b && x);

        // Convert the row-major C array to an Eigen matrix
        Eigen::MatrixXd matA(n, n);
        Eigen::VectorXd vecb(n);

        for (int i = 0; i < n; i++) {
            vecb(i) = b[i];
            for (int j = 0; j < n; j++) {
                matA(i, j) = A[i * n + j];
            }
        }

        // Solve the linear system A x = b
        Eigen::FullPivLU<Eigen::MatrixXd> lu(matA);
        if (!lu.isInvertible()) {
            printf("[dgesv_driver] Warning: matrix is singular or nearly singular\n");
        }

        Eigen::VectorXd vecx = lu.solve(vecb);

        // Copy the result back to the C array
        for (int i = 0; i < n; i++) {
            x[i] = vecx(i);
        }
    }
}