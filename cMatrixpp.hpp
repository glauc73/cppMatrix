#ifndef CMATRIX_HPP
#define CMATRIX_HPP

#include <cstddef>
#include <initializer_list>
#include <iostream> 
#include <iomanip>      
#include <type_traits>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef eps
#define eps 1e-8
#endif

#ifndef CMATRIX_ERROR_DEFINED
#define CMATRIX_ERROR_DEFINED
typedef enum {
    CMATRIX_OK = 0,               // operação realizada com sucesso
    CMATRIX_NULL_POINTER,         // ponteiro nulo passado como argumento
    CMATRIX_ALLOC_ERROR,          // falha de alocação de memória
    CMATRIX_DIMENSION_MISMATCH,   // dimensões incompatíveis entre as matrizes
    CMATRIX_NOT_SQUARE,           // operação exige matriz quadrada
    CMATRIX_SINGULAR_MATRIX,      // matriz singular (não possui inversa)
    CMATRIX_INCOMPATIBLE_RESHAPE, // novo shape tem número de elementos diferente
    CMATRIX_INVALID_DIAG_INPUT,   // diag exige matriz quadrada ou vetor linha/coluna
    CMATRIX_INDEX_OUT_OF_RANGE,   // índice de linha ou coluna fora do intervalo válido
} cmatrix_error;
#endif

typedef enum{
    PAD_NONE = -1,
    PAD_ZERO,
    PAD_REPLICATE,
    PAD_REFLECT
}cmatrix_pad;

static inline const char* cmatrix_strerror(cmatrix_error e){
    switch(e){
        case CMATRIX_OK:                   return "ok";
        case CMATRIX_NULL_POINTER:         return "ponteiro nulo";
        case CMATRIX_ALLOC_ERROR:          return "falha de alocacao";
        case CMATRIX_DIMENSION_MISMATCH:   return "dimensoes incompativeis";
        case CMATRIX_NOT_SQUARE:           return "matriz nao quadrada";
        case CMATRIX_SINGULAR_MATRIX:      return "matriz singular";
        case CMATRIX_INCOMPATIBLE_RESHAPE: return "reshape incompativel";
        case CMATRIX_INVALID_DIAG_INPUT:   return "entrada invalida para diag";
        case CMATRIX_INDEX_OUT_OF_RANGE:   return "indice fora do intervalo";
    }
    return "erro desconhecido";
}

template<typename T>
class Matrix {
    static_assert(std::is_arithmetic<T>::value, "Matrix<T> exige um tipo aritmetico");

private:
    T* data;
    size_t rows_, cols_;
    cmatrix_error err;        // erro da operação que gerou esta matriz
    mutable double det_cache;     // determinante calculado (so vale para matriz quadrada)
    mutable size_t rank_cache;    // posto calculado
    mutable int8_t was_modified;  // 1 se a matriz mudou desde o ultimo escalonamento: det_cache e rank_cache invalidos

    void alloc(size_t r, size_t c){
        data = NULL;
        rows_ = r; cols_ = c;
        err = CMATRIX_OK;
        det_cache = 0;
        rank_cache = 0;
        was_modified = 1;
        if(r * c == 0){ rows_ = cols_ = 0; return; }
        data = (T*) calloc(r * c, sizeof(T));
        if(!data){
            std::cerr << "memoria insuficiente\n";
            rows_ = cols_ = 0;
            err = CMATRIX_ALLOC_ERROR;
        }
    }

    // matriz vazia que carrega o erro, para os metodos que precisam retornar uma matriz
    static Matrix fail(cmatrix_error e, const char* where){
        std::cerr << "cmatrix: " << where << ": " << cmatrix_strerror(e) << '\n';
        Matrix m;
        m.err = e;
        return m;
    }

    static int equal(T a, T b){ return fabs((double)a - (double)b) < eps; }

    void add_rows(size_t r1, size_t r2, double k){
        for(size_t j = 0; j < cols_; j++)
            data[r1*cols_ + j] += (T)(double)(data[r2*cols_ + j] * k);
    }

    void mul_row(size_t row, T k){
        for(size_t j = 0; j < cols_; j++)
            data[row*cols_ + j] *= k;
        was_modified = 1;
    }

public:
    Matrix(){ alloc(0, 0); }

    Matrix(size_t r, size_t c){ alloc(r, c); }

    Matrix(std::initializer_list< std::initializer_list<T> > list){
        size_t m = list.size();
        size_t n = m ? list.begin()->size() : 0;
        alloc(m, n);

        if(!data) return;
        size_t i = 0;
        for(auto line : list){
            if(line.size() != n){
                *this = fail(CMATRIX_DIMENSION_MISMATCH, "construtor");
                return;
            }
            size_t j = 0;
            for(auto v : line) data[i*n + j++] = v;
            i++;
        }
    }

    Matrix(std::initializer_list<T> list){
        alloc(list.size(), 1);
        if(!data) return;
        size_t k = 0;
        for(auto v : list) data[k++] = v;
    }

    Matrix(size_t m, size_t n, const T* mat){
        alloc(m, n);
        if(data && mat) memcpy(data, mat, n*m*sizeof(T));
    }

    Matrix(const Matrix& B){
        alloc(B.rows_, B.cols_);
        if(data) memcpy(data, B.data, B.rows_ * B.cols_ * sizeof(T));
        if(err == CMATRIX_OK) err = B.err;
        was_modified = B.was_modified;
        if(!was_modified){
            det_cache = B.det_cache;
            rank_cache = B.rank_cache;
        }
    }

    Matrix& operator=(const Matrix& B){
        if(this == &B) return *this;
        free(data);
        alloc(B.rows_, B.cols_);
        if(data) memcpy(data, B.data, B.rows_ * B.cols_ * sizeof(T));
        if(err == CMATRIX_OK) err = B.err;
        was_modified = B.was_modified;
        if(!was_modified){
            det_cache = B.det_cache;
            rank_cache = B.rank_cache;
        }
        return *this;
    }

//delete
    ~Matrix(){ free(data); }

    size_t rows() const { return rows_; }
    size_t cols() const { return cols_; }
    cmatrix_error error() const { return err; }

    T& operator()(size_t i, size_t j){ was_modified = 1; return data[i*cols_ + j]; }
    const T& operator()(size_t i, size_t j) const { return data[i*cols_ + j]; }
    
    T& operator()(size_t k){was_modified = 1; return data[k];}
    const T& operator()(size_t k) const{return data[k];}

    T* operator[](size_t i){ was_modified = 1; return data + i*cols_; }
    const T* operator[](size_t i) const { return data + i*cols_; }

    static Matrix identity(size_t n){
        Matrix I(n, n);
        for(size_t i = 0; i < I.rows_; i++){
            for(size_t j = 0; j < I.cols_; j++){
                I.data[i*I.cols_ + j] = (i == j);
            }
        }
        I.det_cache = 1;
        I.rank_cache = n;
        I.was_modified = 0;
        return I;
    }

    static Matrix diag(const Matrix& A){
        int is_col = 0, is_row = 0;
        size_t dim;
        if(A.rows_ == A.cols_){
            is_row = 1, is_col = 1;
            dim = A.rows_;
        }else if(A.rows_ == 1){
            is_row = 1;
            dim = A.cols_;
        }else if(A.cols_ == 1){
            is_col = 1;
            dim = A.rows_;
        }else{
            return fail(CMATRIX_INVALID_DIAG_INPUT, "diag");
        }

        Matrix TMP(dim, dim);
        for(size_t i = 0; i < TMP.rows_; i++){
            TMP.data[i*TMP.cols_ + i] = A.data[(is_col*i)*A.cols_ + is_row*i];
        }
        TMP.was_modified = 1;
        return TMP;
    }

    static Matrix hstack(const Matrix& A, const Matrix& B){
        if(A.rows_ != B.rows_) return fail(CMATRIX_DIMENSION_MISMATCH, "hstack");

        size_t new_cols = A.cols_ + B.cols_;
        Matrix new_matrix(A.rows_, new_cols);
        if(new_matrix.err) return new_matrix;

        for(size_t i = 0; i < A.rows_; i++){
            for(size_t j = 0; j < new_cols; j++){
                if(j < A.cols_){
                    new_matrix.data[i*new_cols + j] = A.data[i*A.cols_ + j];
                } else {
                    new_matrix.data[i*new_cols + j] = B.data[i*B.cols_ + j - A.cols_];
                }
            }
        }
        return new_matrix;
    }

    //concatena duas matrizes de mesmo numero de colunas verticalmente
    static Matrix vstack(const Matrix& A, const Matrix& B){
        if(A.cols_ != B.cols_) return fail(CMATRIX_DIMENSION_MISMATCH, "vstack");

        size_t new_rows = A.rows_ + B.rows_;
        Matrix new_matrix(new_rows, A.cols_);
        if(new_matrix.err) return new_matrix;

        size_t nA = A.rows_ * A.cols_;
        size_t nB = B.rows_ * B.cols_;
        if(nA) memcpy(new_matrix.data, A.data, nA * sizeof(T));
        if(nB) memcpy(new_matrix.data + nA, B.data, nB * sizeof(T));
        return new_matrix;
    }

    Matrix operator+(const Matrix& B) const {
        if(rows_ != B.rows_ || cols_ != B.cols_) return fail(CMATRIX_DIMENSION_MISMATCH, "operator+");
        Matrix R(rows_, cols_);
   
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++)
            R.data[k] = data[k] + B.data[k];
        R.was_modified = 1;
        return R;
    }

    Matrix operator-(const Matrix& B) const {
        if(rows_ != B.rows_ || cols_ != B.cols_) return fail(CMATRIX_DIMENSION_MISMATCH, "operator-");
        Matrix R(rows_, cols_);
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++)
            R.data[k] = data[k] - B.data[k];
        R.was_modified = 1;
        return R;
    }

    // produto de Hadamard
    Matrix operator%(const Matrix& B) const {
        if(cols_ != B.cols_ || rows_ != B.rows_) return fail(CMATRIX_DIMENSION_MISMATCH, "operator%");
        Matrix R(rows_, cols_);
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++)
            R.data[k] = data[k] * B.data[k];
        R.was_modified = 1;
        return R;
    }

    // produto matricial
    Matrix operator*(const Matrix& B) const {
        if(cols_ != B.rows_) return fail(CMATRIX_DIMENSION_MISMATCH, "operator*");

        Matrix C(rows_, B.cols_);
        if(C.err) return C;

        //aplica o algoritmo de multiplicação de matrizes;
        #pragma omp parallel for
        for(size_t i = 0; i < C.rows_; i++){
            for(size_t k = 0; k < cols_; k++){
                T aik = data[i*cols_ + k];
                for(size_t j = 0; j < C.cols_; j++){
                    C.data[i*C.cols_ + j] += aik * B.data[k*B.cols_ + j];
                }
            }
        }
        C.was_modified = 1;
        return C;
    }

    // scale
    Matrix operator*(T alpha) const {
        Matrix R(rows_, cols_);
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++)
            R.data[k] = data[k] * alpha;
        R.was_modified = 1;
        return R;
    }

    friend Matrix operator*(T alpha, const Matrix& A){ return A * alpha; }

    Matrix operator/(T alpha) const {
        Matrix R(rows_, cols_);
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++)
            R.data[k] = data[k] / alpha;
        R.was_modified = 1;
        return R;
    }

    Matrix operator-() const { return (*this) * (T)-1; }

    Matrix operator^(unsigned n) const { return pow(n); }

    Matrix operator|(const Matrix& B) const { return hstack(*this, B); }

    Matrix operator~() const { return transp(); }

    Matrix& operator+=(const Matrix& B){ return *this = *this + B; }
    Matrix& operator-=(const Matrix& B){ return *this = *this - B; }
    Matrix& operator%=(const Matrix& B){ return *this = *this % B; }
    Matrix& operator*=(const Matrix& B){ return *this = *this * B; }
    Matrix& operator*=(T alpha){ return *this = *this * alpha; }
    Matrix& operator/=(T alpha){ return *this = *this / alpha; }
    Matrix& operator^=(unsigned n){ return *this = pow(n); }

    int operator==(const Matrix& B) const {
        if(rows_ != B.rows_ || cols_ != B.cols_) return 0;
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++)
            if(!equal(data[k], B.data[k])) return 0;
        return 1;
    }
    int operator!=(const Matrix& B) const { return !(*this == B); }

    friend std::ostream& operator<<(std::ostream& os, const Matrix& A){
        std::ios::fmtflags old_flags = os.flags();
        os << std::fixed;   // so afeta float/double

        for(size_t i = 0; i < A.rows_; i++){
            for(size_t j = 0; j < A.cols_; j++){
                T v = A.data[i*A.cols_ + j];
                if(fabs((double)v) < eps) v = 0;    // resolve o problema do -0.00
                os << +v << '\t';   // o + unario faz char e uint8_t sairem como numero
            }
            os << '\n';
        }
        os << '\n';

        os.flags(old_flags);
        return os;
    }

    friend std::istream& operator>>(std::istream& is, Matrix& A){
        for(size_t i = 0; i < A.rows_; i++){
            for(size_t j = 0; j < A.cols_; j++){
                // char e uint8_t seriam lidos como caractere; le como inteiro e converte
                if(std::is_integral<T>::value && sizeof(T) == 1){
                    int t;
                    is >> t;
                    A.data[i*A.cols_ + j] = (T)t;
                }else{
                    is >> A.data[i*A.cols_ + j];
                }
            }
        }
        A.was_modified = 1;
        return is;
    }

    cmatrix_error print(int precision = 3) const {
        std::streamsize old_prec = std::cout.precision();
        std::cout << std::setprecision(precision) << *this;
        std::cout.precision(old_prec);
        return CMATRIX_OK;
    }

    cmatrix_error fprint(FILE* f, int precision = 3) const {
        if(!f) return CMATRIX_NULL_POINTER;
        for(size_t i = 0; i < rows_; i++){
            for(size_t j = 0; j < cols_; j++){
                double v = (double)data[i*cols_ + j];
                if(fabs(v) < eps) v = 0; // resolve o problema do -0.00
                fprintf(f, "%.*lf", precision, v);
                fputc('\t', f);
            }
            fputc('\n', f);
        }
        fputc('\n', f);
        return CMATRIX_OK;
    }

    cmatrix_error reshape(size_t m, size_t n){
        if(rows_*cols_ != m*n){
            return CMATRIX_INCOMPATIBLE_RESHAPE;
        }
        rows_ = m;
        cols_ = n;

        was_modified = 1;
        return CMATRIX_OK;
    }

    cmatrix_error fill(T value){
        size_t n = rows_ * cols_;
        for(size_t i = 0; i < n; i++){
            data[i] = value;
        }
        was_modified = 1;
        return CMATRIX_OK;
    }

    cmatrix_error fill_rand(T min, T max, int only_int = 0){
        if(min > max){
            T t = min; min = max; max = t;
        }

        long long r = (long long)(max - min + 1);
        size_t n = rows_ * cols_;
        for(size_t k = 0; k < n; k++){
            if(std::is_integral<T>::value){
                data[k] = (T)(min + rand() % r);
            }else{
                double scale = (double)rand() / (double) RAND_MAX;
                data[k] = only_int ? (T)(min + rand() % r) : (T)(min + scale * (max - min));
            }
        }
        was_modified = 1;
        return CMATRIX_OK;
    }

    cmatrix_error swapRows(size_t r1, size_t r2){
        if(r1 >= rows_ || r2 >= rows_) return CMATRIX_INDEX_OUT_OF_RANGE;
        if(r1 == r2) return CMATRIX_OK;
        T* a = data + r1*cols_;
        T* b = data + r2*cols_;
        for(size_t j = 0; j < cols_; j++){
            T t = a[j]; a[j] = b[j]; b[j] = t;
        }
        was_modified = 1;
        return CMATRIX_OK;
    }

    cmatrix_error swapCols(size_t c1, size_t c2){
        if(c1 >= cols_ || c2 >= cols_) return CMATRIX_INDEX_OUT_OF_RANGE;
        if(c1 == c2) return CMATRIX_OK;

        //a matriz é armazenada por linhas: o elemento (i, c) fica em data[i*cols_ + c]
        for(size_t i = 0; i < rows_; i++){
            T tmp = data[i*cols_ + c1];
            data[i*cols_ + c1] = data[i*cols_ + c2];
            data[i*cols_ + c2] = tmp;
        }
        was_modified = 1;
        return CMATRIX_OK;
    }

    cmatrix_error setCol(const Matrix& A, size_t col){
        if(col >= cols_) return CMATRIX_INDEX_OUT_OF_RANGE;
        if(A.cols_ > 1) return CMATRIX_DIMENSION_MISMATCH;
        if(rows_ < A.rows_) return CMATRIX_DIMENSION_MISMATCH;

        for(size_t i = 0; i < A.rows_; i++){
            size_t idx_self = i*cols_ + col;
            data[idx_self] = A.data[i];
        }
        for(size_t i = A.rows_; i < rows_; i++){
            size_t idx = i*cols_ + col;
            data[idx] = 0;
        }
        was_modified = 1;
        return CMATRIX_OK;
    }

    cmatrix_error setRow(const Matrix& A, size_t row){
        if(row >= rows_) return CMATRIX_INDEX_OUT_OF_RANGE;
        if(A.rows_ > 1) return CMATRIX_DIMENSION_MISMATCH;
        if(cols_ < A.cols_) return CMATRIX_DIMENSION_MISMATCH;

        for(size_t j = 0; j < A.cols_; j++){
            size_t idx_self = row*cols_ + j;
            data[idx_self] = A.data[j];
        }
        for(size_t j = A.cols_; j < cols_; j++){
            size_t idx = row*cols_ + j;
            data[idx] = 0;
        }
        was_modified = 1;
        return CMATRIX_OK;
    }
    
    template<typename F>
    Matrix apply(F func) const{
        size_t quant = rows_ * cols_;
        Matrix tmp = *this;
        for(size_t i = 0; i < quant; i++){
            tmp(i) = (T)func(tmp(i));
        }
        return tmp;
    }

    Matrix transp() const {
        Matrix tmp(cols_, rows_);
        for(size_t i = 0; i < rows_; i++){
            for(size_t j = 0; j < cols_; j++){
                tmp.data[j*tmp.cols_ + i] = data[i*cols_ + j];
            }
        }
        tmp.was_modified = was_modified;
        tmp.det_cache = det_cache;     // det(A^T) = det(A)
        tmp.rank_cache = rank_cache;   // rank(A^T) = rank(A)
        return tmp;
    }

    Matrix slice(size_t i0, size_t i1, size_t j0, size_t j1) const {
        size_t m = rows_;   size_t n = cols_;

        if(i1 < i0) {size_t tmp = i0; i0 = i1; i1 = tmp;}
        if(j1 < j0) {size_t tmp = j0; j0 = j1; j1 = tmp;}

        if(i1 >= m || j1 >= n) return fail(CMATRIX_INDEX_OUT_OF_RANGE, "slice");

        size_t slice_m = i1 - i0 + 1;
        size_t slice_n = j1 - j0 + 1;

        Matrix out(slice_m, slice_n);
        for(size_t i = 0; i < slice_m; i++)
            for(size_t j = 0; j < slice_n; j++)
                out.data[i*slice_n + j] = data[(i + i0)*n + j + j0];
        return out;
    }

    Matrix getCol(size_t col) const {
        if(col >= cols_) return fail(CMATRIX_INDEX_OUT_OF_RANGE, "getCol");
        return slice(0, rows_ - 1, col, col);
    }

    Matrix getRow(size_t row) const {
        if(row >= rows_) return fail(CMATRIX_INDEX_OUT_OF_RANGE, "getRow");
        return slice(row, row, 0, cols_ - 1);
    }

    Matrix pow(unsigned n) const {
        if(cols_ != rows_) return fail(CMATRIX_NOT_SQUARE, "pow");
        if(n == 0) return identity(rows_);

        Matrix self(*this);
        n--;
        Matrix base(*this);
        while(n > 0){
            if(n & 1){
                self = self * base;
            }
            base = base * base;
            n >>= 1;
        }
        self.was_modified = 1;
        return self;
    }

    int atLeast(T value) const {
        size_t n = cols_ * rows_;
        for(size_t i = 0; i < n; i++){
            if(data[i] < value) return 0;
        }
        return 1;
    }

private:
    void update_cache() const {
        Matrix TMP(*this);

        double det_fact = 1;
        double det = 1;

        size_t i, j, i0 = 0;
        for(j = 0; j < TMP.cols_; j++){
            i = i0;
            while(i < TMP.rows_ && equal(TMP.data[i*TMP.cols_ + j], 0)) i++;
            if(i == TMP.rows_) //procura o primeiro elemento nao nulo em uma coluna
                continue;
            if(i != i0){
                TMP.swapRows(i0, i);
                det *= -1; //trocar linhas equivale a multiplicar o determinante por -1
            }

            for(i = i0 + 1; i < TMP.rows_; i++){
                double pivot = TMP.data[i0*TMP.cols_ + j]; //pivot recebe o primeiro elemento nao nulo
                if(!equal(TMP.data[i*TMP.cols_ + j], 0)){
                    double aij = TMP.data[i*TMP.cols_ + j];

                    TMP.mul_row(i, pivot); // multiplica uma linha pelo pivot
                    det_fact *= pivot; //custo é multiplicar o pivot pelo denominador

                    TMP.add_rows(i, i0, -aij); //adiciona a linha i pela linha do pivo por -aij para zerar as linhas abaixo
                }
            }
            i0++; // cada coluna com pivo aumenta o posto em 1
        }

        rank_cache = i0; // numero de pivos encontrados

        if(rows_ == cols_){
            for(size_t k = 0; k < TMP.rows_; k++){
                det *= TMP.data[k*TMP.cols_ + k]; //apos o escalonamento o determinante é o produto da diagonal principal
            }
            det_cache = det / det_fact; //divide pelos fatores acumulados nas transformações
        }else{
            det_cache = NAN;
        }

        was_modified = 0; //agora os dois caches estao corretos
    }

public:
    double det() const {
        if(cols_ != rows_){
            std::cerr << "Determinante so e definido para matrizes quadradas\n";
            return NAN;
        }
        if(was_modified) update_cache(); //se nenhum metodo modificou a matriz, o determinante e retornado em O(1)
        return det_cache;
    }

    size_t rank() const {
        if(was_modified) update_cache(); //se nenhum metodo modificou a matriz, o posto e retornado em O(1)
        return rank_cache;
    }

    Matrix ref(FILE* steps = NULL) const {
        Matrix self(*this);
        size_t i, j, i0 = 0;

        for(j = 0; j < self.cols_; j++){
            i = i0; //inicializa a primeira linha para buscar
            while(i < self.rows_ && equal(self.data[i*self.cols_ + j], 0)) i++; //procura o primeiro elemento nao nulo na coluna
            if(i == self.rows_) //se nao encontrou, continua
                continue;
            if(i != i0){
                self.swapRows(i0, i);
                if(steps){
                    fprintf(steps, "( L%zu <-> L%zu )\n\n", i0 + 1, i + 1);
                    self.fprint(steps);
                }
            }

            for(i = i0 + 1; i < self.rows_; i++){
                double pivot = self.data[i0*self.cols_ + j]; //atribui o elemento nao nulo ao pivo
                if(!equal(self.data[i*self.cols_ + j], 0)){
                    double aij = self.data[i*self.cols_ + j];

                    self.mul_row(i, pivot);
                    self.add_rows(i, i0, -aij);
                    //ao encontrar um elemento nao nulo abaixo do pivo,
                    //faz as combinações lineares necessarias para zerar os elementos abaixo do pivo
                    if(steps){
                        fprintf(steps, "( L%zu <- %.3lfL%zu %+.3lfL%zu )\n\n", i + 1, pivot, i + 1, -aij, i0 + 1);
                        self.fprint(steps);
                    }
                }
            }
            i0++;
        }

        self.was_modified = 1;
        return self;
    }

    //coloca a matriz na sua Forma Escalonada Reduzida por Linhas
    Matrix rref(FILE* steps = NULL) const {
        static_assert(!std::is_integral<T>::value, "rref so faz sentido para ponto flutuante");
        Matrix self = ref(steps);

        size_t j0 = 0, i = 0;
        //aqui aplica o mesmo raciocinio do escalonamento, mas procurando o pivo na linha e zerando todos acima dele
        for(i = 0; i < self.rows_; i++){
            size_t j = j0;
            while(j < self.cols_ && equal(self.data[i*self.cols_ + j], 0)) j++;
            if(j == self.cols_) continue;

            double pivot = self.data[i*self.cols_ + j];
            if(!equal(pivot, 1)){
                self.mul_row(i, 1/pivot); //transforma cada pivo em 1 dividindo a linha por pivot
                if(steps){
                    fprintf(steps, "( L%zu <- (1/%+.3lf)*L%zu )\n\n", i + 1, pivot, i + 1);
                    self.fprint(steps);
                }
            }

            for(int k = (int)i - 1; k >= 0; k--){
                T akj = self.data[k*self.cols_ + j];
                if(!equal(akj, 0)){
                    self.add_rows(k, i, -akj);
                    if(steps){
                        fprintf(steps, "( L%d <- L%d %+.3lfL%zu )\n\n", k + 1, k + 1, (double)-akj, i + 1);
                        self.fprint(steps);
                    }
                }
            }
            j0 = j + 1; // como um pivo na linha seguinte só pode acontecer mais a direita, procuramos a partir da direita de j
        }
        self.was_modified = 1;
        return self;
    }

    //retorna a inversa
    Matrix inv() const {
        static_assert(!std::is_integral<T>::value, "inv so faz sentido para ponto flutuante");
        if(cols_ != rows_) return fail(CMATRIX_NOT_SQUARE, "inv");

        Matrix I = identity(rows_);
        Matrix TMP = hstack(*this, I).rref();

        for(size_t i = 0; i < rows_; i++){
            for(size_t j = 0; j < cols_; j++){
                if(!equal(TMP.data[i*TMP.cols_ + j], (i == j))){
                    return fail(CMATRIX_SINGULAR_MATRIX, "inv");
                }
            }
        }

        for(size_t i = 0; i < I.rows_; i++){
            for(size_t j = 0; j < I.cols_; j++){
                I.data[i*I.cols_ + j] = TMP.data[i*TMP.cols_ + j + I.cols_];
            }
        }
        I.was_modified = 1;
        return I;
    }

    double dot(const Matrix& A) const {
        size_t n = rows_ * cols_;
        if(n != A.cols_ * A.rows_) return NAN;

        double dot = 0;
        for(size_t k = 0; k < n; k++){
            dot += (double)data[k] * (double)A.data[k];
        }
        return dot;
    }

    double tr() const {
        if(this->cols_ != this->rows_) return NAN;
        double tr = 0;
        int n = this->cols();
        for(int i = 0; i < n; i++)
            tr += (*this)(i, i);
        return tr;
    }

    double norm() const {
        double dt = this->dot(*this);
        return isnan(dt) ? NAN : sqrt(dt);
    } 
    
    Matrix pad(size_t prow, size_t pcol, cmatrix_pad mode = PAD_ZERO) const {
        if(mode == PAD_REFLECT && (prow > rows_ || pcol > cols_))
            return fail(CMATRIX_DIMENSION_MISMATCH, "pad"); int m = this->rows_, n = this->cols_;
       
        Matrix padJl(m, pcol), padJr(m, pcol);
        Matrix padIt(prow, n + 2*pcol), padIb(prow, n + 2*pcol); 
        Matrix M = *this;
        if(mode == 0){
            if(pcol > 0) M = padJl | *this | padJr;
            if(prow > 0) M = vstack(vstack(padIt, M), padIb);
            return M;
        }

        for(int j = 0; j < pcol; j++){
            int src_r = mode == 1 ? M.cols() - 1 : M.cols() - j - 1;
            int src_l = mode == 1 ? 0 : j; 
            padJl.setCol(M.getCol(src_l), pcol - j - 1);
            padJr.setCol(M.getCol(src_r), j);
        }
        if(pcol > 0) M = padJl | M | padJr;

        for(int i = 0; i < prow; i++){
            int src_b = mode == 1 ? M.rows() - 1 : M.rows() - i - 1;
            int src_t = mode == 1 ? 0 : i; 
            padIt.setRow(M.getRow(src_t), prow - i - 1);
            padIb.setRow(M.getRow(src_b), i);
        }
        if(prow > 0) M = vstack(vstack(padIt, M), padIb);
        return M;
    }

    Matrix conv(const Matrix &K, cmatrix_pad padding = PAD_NONE) const {
        if(K.rows_ % 2 == 0 || K.cols_ % 2 == 0 || K.rows_ > this->rows_ || K.cols_ > this->cols_)
            return fail(CMATRIX_DIMENSION_MISMATCH, "conv");
        int ri = K.rows_/2, rj = K.cols_/2;

        Matrix M = padding == -1 ? *this : pad(ri, rj, padding); 
        int m = M.rows(), n = M.cols();
        Matrix Cov(m - 2*ri, n - 2*rj);           

        for(int i = ri; i < m - ri; i++){
            for(int j = rj; j < n - rj; j++){
                double dot = 0;
                for(int ki = -ri; ki <= ri; ki++){
                    for(int kj = -rj; kj <= rj; kj++){
                        dot += M(i + ki, j + kj) * K(ri - ki, rj - kj); //usa '-' porque na covolução inverte o vetor 
                    }
                }
                Cov(i - ri, j - rj) = dot;
            }
        }
        return Cov;
    }

    Matrix corr(const Matrix &K, cmatrix_pad padding = PAD_NONE) const {
        if(K.rows_ % 2 == 0 || K.cols_ % 2 == 0 || K.rows_ > this->rows_ || K.cols_ > this->cols_)
            return fail(CMATRIX_DIMENSION_MISMATCH, "conv");
        int ri = K.rows_/2, rj = K.cols_/2;

        Matrix M = padding == -1 ? *this : pad(ri, rj, padding); 
        int m = M.rows(), n = M.cols();
        Matrix Cov(m - 2*ri, n - 2*rj);           

        for(int i = ri; i < m - ri; i++){
            for(int j = rj; j < n - rj; j++){
                double dot = 0;
                for(int ki = -ri; ki <= ri; ki++){
                    for(int kj = -rj; kj <= rj; kj++){
                        dot += M(i + ki, j + kj) * K(ri + ki, rj + kj);
                    }
                }
                Cov(i - ri, j - rj) = dot;
            }
        }
        return Cov;
    }
    

};

typedef Matrix<double> cMatrix; 

#endif // CMATRIX_HPP
