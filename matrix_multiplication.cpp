#include <iostream>
#include <string>
#include <cmath>
#include <stdexcept>
#include <chrono>
#include <random>

// Matrix of vectors

struct Matrix;
Matrix strassen_method(const Matrix *A, const Matrix *B);
Matrix square_matrix_multiply(const Matrix *A, const Matrix *B);

// util functions
struct Matrix
{
  int **data;
  int n;
};

Matrix allocate_matrix(int n)
{
  Matrix mat;
  mat.n = n;
  mat.data = new int*[n];
  for (int i = 0; i < n; ++i)
  {
    mat.data[i] = new int[n]();
  }
  return mat;
}

void free_matrix(Matrix *mat)
{
  if (mat == nullptr || mat->data == nullptr)
  {
    return;
  }
  for (int i = 0; i < mat->n; ++i)
  {
    delete[] mat->data[i];
  }
  delete[] mat->data;
  mat->data = nullptr;
  mat->n = 0;
}

Matrix create_random_matrix(int n)
{
  Matrix mat = allocate_matrix(n);
  std::random_device rd;
  std::mt19937 gen(rd());
  std::uniform_int_distribution<> distrib(-100, 100);

  for (int i = 0; i < n; ++i)
  {
    for (int j = 0; j < n; ++j)
    {
      mat.data[i][j] = distrib(gen);
    }
  }
  return mat;
}

void print_matrix(const Matrix *mat)
{
  if (mat == nullptr || mat->data == nullptr)
  {
    std::cout << "[ Empty Matrix ]" << std::endl;
    return;
  }
  for (int i = 0; i < mat->n; ++i) 
  {
    for (int j = 0; j < mat->n; ++j) {
      std::cout << mat->data[i][j] << "\t";
    }
    std::cout << std::endl;
  }
}

Matrix add_matrices(const Matrix *A, const Matrix *B) 
{
  int n = A->n;
  Matrix C = allocate_matrix(n);
  for (int i = 0; i < n; ++i) 
  {
    for (int j = 0; j < n; ++j) 
    {
      C.data[i][j] = A->data[i][j] + B->data[i][j];
    }
  }
  return C;
}

Matrix subtract_matrices(const Matrix *A, const Matrix *B) 
{
  int n = A->n;
  Matrix C = allocate_matrix(n);
  for (int i = 0; i < n; ++i) 
  {
    for (int j = 0; j < n; ++j) 
    {
      C.data[i][j] = A->data[i][j] - B->data[i][j];
    }
  }
  return C;
}

// --- Algo 1: Square-Matrix-Multiply on page 75 (running time Θ(n3)).
Matrix square_matrix_multiply(const Matrix *A, const Matrix *B)
{
  int n = A->n;
  Matrix C = allocate_matrix(n);

  for (int i = 0; i < n; ++i)
  {
    for (int k = 0; k < n; ++k)
    {
      for (int j = 0; j < n; ++j)
      {
        C.data[i][j] += A->data[i][k] * B->data[k][j];
      }
    }
  }
  return C;
}
// --- Algo 2: Square-Matrix-Multiply-Recursive on page 77 (running time Θ(n3)).
// helpers for recursor
/* @brief Take in two sub-matrices by indices, adds them and stores in new matrix
 * @params rA, cA: Starting row and col for sub-matrix in A
 * @params rB, cB: "      "             for sub-matrix in B
 */
void square_matrix_multiply_recursive(Matrix *C, const Matrix *A, const Matrix *B,
                                      int rC, int cC, int rA, int cA, int rB, int cB, int n )
{
  if (n == 1)
  {
    C->data[rC][cC] += A->data[rA][cA] * B->data[rB][cB];
    return;
  }

  int new_size = n / 2;

  // C11 = A11*B11 + A12*B21
  square_matrix_multiply_recursive(C, A, B, rC, cC, rA, cA, rB, cB, new_size);
  square_matrix_multiply_recursive(C, A, B, rC, cC, rA, cA + new_size, rB + new_size, cB, new_size);
  // C12 = A11*B12 + A12*B22
  square_matrix_multiply_recursive(C, A, B, rC, cC + new_size, rA, cA, rB, cB + new_size, new_size);
  square_matrix_multiply_recursive(C, A, B, rC, cC + new_size, rA, cA + new_size, rB + new_size, cB, new_size);
  // C21 = A21*B11 + A22*B21
  square_matrix_multiply_recursive(C, A, B, rC + new_size, cC, rA + new_size, cA, rB, cB, new_size);
  square_matrix_multiply_recursive(C, A, B, rC + new_size, cC, rA + new_size, cA + new_size, rB + new_size, cB, new_size);
  // C22 = A21*B12 + A22*B22
  square_matrix_multiply_recursive(C, A, B, rC + new_size, cC + new_size, rA + new_size, cA, rB, cB + new_size, new_size);
  square_matrix_multiply_recursive(C, A, B, rC + new_size, cC + new_size, rA + new_size, cA + new_size, rB + new_size, cB + new_size, new_size);
}

Matrix recursor(const Matrix *A, const Matrix *B)
{
  int n = A->n;
  Matrix C = allocate_matrix(n);
  square_matrix_multiply_recursive(&C, A, B, 0, 0, 0, 0, 0, 0, n);
  return C;
}

// --- Algo 3: Strassens-Method as described on pages 79 – 82 (running time Θ(n2.81)).
void split_matrix(const Matrix *M, Matrix *T, int rM, int cM) {
  for (int i = 0; i < T->n; ++i) 
  {
    for (int j = 0; j < T->n; ++j) 
    {
      T->data[i][j] = M->data[rM + i][cM + j];
    }
  }
}

void join_matrices(Matrix *C, const Matrix *C11, const Matrix *C12, const Matrix *C21, const Matrix *C22)
{
  int new_size = C11->n;
  for (int i = 0; i < new_size; ++i)
  {
    for (int j = 0; j < new_size; ++j)
    {
      C->data[i][j] = C11->data[i][j];
      C->data[i][j + new_size] = C12->data[i][j];
      C->data[i + new_size][j] = C21->data[i][j];
      C->data[i + new_size][j + new_size] = C22->data[i][j];
    }
  }
}


Matrix strassen_method(const Matrix *A, const Matrix *B)
{
  int n = A->n;
  if (n <= 64)
  {
    return square_matrix_multiply(A, B);
  }

  Matrix C = allocate_matrix(n);
  int new_size = n / 2;

  Matrix A11 = allocate_matrix(new_size), A12 = allocate_matrix(new_size), A21 = allocate_matrix(new_size), A22 = allocate_matrix(new_size);
  Matrix B11 = allocate_matrix(new_size), B12 = allocate_matrix(new_size), B21 = allocate_matrix(new_size), B22 = allocate_matrix(new_size);

  split_matrix(A, &A11, 0, 0); split_matrix(A, &A12, 0, new_size);
  split_matrix(A, &A21, new_size, 0); split_matrix(A, &A22, new_size, new_size);
  split_matrix(B, &B11, 0, 0); split_matrix(B, &B12, 0, new_size);
  split_matrix(B, &B21, new_size, 0); split_matrix(B, &B22, new_size, new_size);

  Matrix S1 = subtract_matrices(&B12, &B22);
  Matrix S2 = add_matrices(&A11, &A12);
  Matrix S3 = add_matrices(&A21, &A22);
  Matrix S4 = subtract_matrices(&B21, &B11);
  Matrix S5 = add_matrices(&A11, &A22);
  Matrix S6 = add_matrices(&B11, &B22);
  Matrix S7 = subtract_matrices(&A12, &A22);
  Matrix S8 = add_matrices(&B21, &B22);
  Matrix S9 = subtract_matrices(&A11, &A21);
  Matrix S10 = add_matrices(&B11, &B12);

  Matrix P1 = strassen_method(&A11, &S1);
  Matrix P2 = strassen_method(&S2, &B22);
  Matrix P3 = strassen_method(&S3, &B11);
  Matrix P4 = strassen_method(&A22, &S4);
  Matrix P5 = strassen_method(&S5, &S6);
  Matrix P6 = strassen_method(&S7, &S8);
  Matrix P7 = strassen_method(&S9, &S10);

  free_matrix(&S1); free_matrix(&S2); free_matrix(&S3); free_matrix(&S4); free_matrix(&S5);
  free_matrix(&S6); free_matrix(&S7); free_matrix(&S8); free_matrix(&S9); free_matrix(&S10);

  Matrix temp1 = add_matrices(&P5, &P4);
  Matrix temp2 = subtract_matrices(&temp1, &P2);
  Matrix C11 = add_matrices(&temp2, &P6);
  free_matrix(&temp1); free_matrix(&temp2);

  Matrix C12 = add_matrices(&P1, &P2);
  Matrix C21 = add_matrices(&P3, &P4);

  temp1 = add_matrices(&P5, &P1);
  temp2 = add_matrices(&P3, &P7);
  Matrix C22 = subtract_matrices(&temp1, &temp2);
  free_matrix(&temp1); free_matrix(&temp2);

  free_matrix(&P1); free_matrix(&P2); free_matrix(&P3); free_matrix(&P4);
  free_matrix(&P5); free_matrix(&P6); free_matrix(&P7);

  join_matrices(&C, &C11, &C12, &C21, &C22);

  free_matrix(&C11); free_matrix(&C12); free_matrix(&C21); free_matrix(&C22);
  free_matrix(&A11); free_matrix(&A12); free_matrix(&A21); free_matrix(&A22);
  free_matrix(&B11); free_matrix(&B12); free_matrix(&B21); free_matrix(&B22);

  return C;
}

Matrix multiply_wrapper(const Matrix *A, const Matrix *B, Matrix (*func)(const Matrix*, const Matrix*)) {
  int n = A->n;
  if (n == 0) 
  {
    return allocate_matrix(0);
  }

  int m = 1;
  while (m < n) m *= 2;

  if (n == m) {
      return func(A, B);
  }

  Matrix A_padded = allocate_matrix(m);
  Matrix B_padded = allocate_matrix(m);
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      A_padded.data[i][j] = A->data[i][j];
      B_padded.data[i][j] = B->data[i][j];
    }
  }

  Matrix C_padded = func(&A_padded, &B_padded);
  Matrix C = allocate_matrix(n);

  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) {
      C.data[i][j] = C_padded.data[i][j];
    }
  }

  free_matrix(&A_padded);
  free_matrix(&B_padded);
  free_matrix(&C_padded);

  return C;
}

int main(int argc, char *argv[])
{
  if (argc != 3)
  {
    std::cerr << "Usage: " << argv[0] << " <matrix_dimension> <num_runs>" << std::endl;
    return 1;
  }
  srand(time(nullptr));

  int n = std::stoi(argv[1]);
  int num_runs = std::stoi(argv[2]);

  long long total_time_iterative = 0;
  long long total_time_recursive = 0;
  long long total_time_strassen = 0;

  for (int i = 0; i < num_runs; ++i)
  {
    Matrix A = create_random_matrix(n);
    Matrix B = create_random_matrix(n);
    Matrix C;

    auto start = std::chrono::high_resolution_clock::now();
    C = square_matrix_multiply(&A, &B);
    auto end = std::chrono::high_resolution_clock::now();
    total_time_iterative += std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    free_matrix(&C);

    start = std::chrono::high_resolution_clock::now();
    C = multiply_wrapper(&A, &B, recursor);
    end = std::chrono::high_resolution_clock::now();
    total_time_recursive += std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    free_matrix(&C);

    start = std::chrono::high_resolution_clock::now();
    C = multiply_wrapper(&A, &B, strassen_method);
    end = std::chrono::high_resolution_clock::now();
    total_time_strassen += std::chrono::duration_cast<std::chrono::microseconds>(end - start).count();
    free_matrix(&C);

    free_matrix(&A);
    free_matrix(&B);
  }
  double avg_iterative = static_cast<double>(total_time_iterative) / num_runs;
  double avg_recursive = static_cast<double>(total_time_recursive) / num_runs;
  double avg_strassen = static_cast<double>(total_time_strassen) / num_runs;

  std::cout << n << ",iterative," << avg_iterative << std::endl;
  std::cout << n << ",recursive," << avg_recursive << std::endl;
  std::cout << n << ",strassen," << avg_strassen << std::endl;

  return 0;
}