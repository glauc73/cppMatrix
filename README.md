# cppMatrix — Biblioteca Genérica de Matrizes em C++ no Estilo C

> Álgebra linear com sobrecarga de operadores e templates, mantendo o código o mais próximo possível de C.

![C++11](https://img.shields.io/badge/C%2B%2B-11-blue)
![header-only](https://img.shields.io/badge/header--only-sim-green)

---

## Sumário

- [Sobre o projeto](#sobre-o-projeto)
- [Funcionalidades](#funcionalidades)
- [Estrutura de arquivos](#estrutura-de-arquivos)
- [Pré-requisitos](#pré-requisitos)
- [Instalação](#instalação)
- [Compilação](#compilação)
  - [Linux / macOS](#linux--macos)
  - [Windows (MinGW / MSYS2)](#windows-mingw--msys2)
- [Como usar a biblioteca](#como-usar-a-biblioteca)
- [Exemplo completo](#exemplo-completo)
- [Exemplo: regressão por mínimos quadrados](#exemplo-regressão-por-mínimos-quadrados)
- [Referência da API](#referência-da-api)
- [FAQ](#faq)
- [Contribuindo](#contribuindo)

---

## Sobre o projeto

**cppMatrix** é a versão em C++ da [cmatrix](https://github.com/glauc73/cmatrix). Do C++ ela usa só o necessário: a classe, o template de tipo, a sobrecarga de operadores, o `iostream` e o gerenciamento automático de memória. Todo o resto é C: `calloc`/`free`, `memcpy`, `fprintf`, ponteiros de função e códigos de erro em vez de exceções.

- **Header-only:** basta incluir `cppMatrix.hpp`.
- **Genérica:** `Matrix<int>`, `Matrix<float>`, `Matrix<double>` e qualquer tipo numérico.
- **Operadores:** `A + B`, `A * B`, `A % B`, `~A`, `A | b`, `A[i][j]`...
- **Memória automática:** a matriz é liberada sozinha ao sair do escopo.
- **Cache de determinante e posto:** `det()` e `rank()` só recalculam se a matriz mudou.
- **Erros no estilo C:** códigos `cmatrix_error`, sem exceções.

---

## Funcionalidades

| Funcionalidade | Descrição |
|---|---|
| Aritmética | soma, subtração, produto matricial, produto por escalar, Hadamard, potência |
| Construção | por dimensões, a partir de array, por lista (`{{1, 2}, {3, 4}}`), identidade, diagonal |
| Acesso | `A(i, j)`, `A[i][j]` e `v(k)` para vetores |
| Estrutura | transposta, concatenação horizontal e vertical, slice, linhas e colunas |
| Escalonamento | forma escalonada (`ref`) e reduzida (`rref`), com registro opcional dos passos em arquivo |
| Álgebra linear | determinante, posto, inversa, produto interno |
| Preenchimento | valor fixo, aleatório, função aplicada a cada elemento |
| Entrada e saída | `std::cout << A`, `std::cin >> A`, `print(precisao)`, `fprint(arquivo, precisao)` |

---

## Estrutura de arquivos

```
cppMatrix/
├── cppMatrix.hpp        # a biblioteca inteira
├── exemplos/
│   ├── exemplo.cpp      # tour pelos operadores e métodos
│   ├── regressao.cpp    # mínimos quadrados com base de funções
│   └── in.txt           # entrada de exemplo para a regressão
└── README.md
```

> **Regra de ouro:** inclua o `cppMatrix.hpp` uma vez por arquivo `.cpp`. Ele tem include guard, então incluir mais de uma vez não causa erro.

---

## Pré-requisitos

### Linux / macOS

- Um compilador com suporte a C++11 (`g++` 4.8+ ou `clang++` 3.3+).

```bash
# Arch
sudo pacman -S gcc
# Fedora
sudo dnf install gcc-c++
# Debian / Ubuntu
sudo apt install g++
```

### Windows

- MinGW-w64 ou MSYS2 com `g++`.

```bash
pacman -S mingw-w64-ucrt-x86_64-gcc
```

---

## Instalação

Não há nada para instalar: clone o repositório e copie o `cppMatrix.hpp` para o seu projeto.

```bash
git clone https://github.com/glauc73/cppMatrix.git
```

---

## Compilação

### Linux / macOS

```bash
g++ -std=c++11 -O2 main.cpp -o main
./main
```

### Windows (MinGW / MSYS2)

```bash
g++ -std=c++11 -O2 main.cpp -o main.exe
main.exe
```

Para compilar os exemplos:

```bash
cd exemplos
g++ -std=c++11 -O2 exemplo.cpp -o exemplo && ./exemplo
g++ -std=c++11 -O2 regressao.cpp -o regressao && ./regressao < in.txt
```

---

## Como usar a biblioteca

### Incluindo no projeto

```cpp
#include "cppMatrix.hpp"
```

Os nomes `cmatrix_int`, `cmatrix_float` e `cmatrix_double` são apelidos de `Matrix<int>`, `Matrix<float>` e `Matrix<double>`.

### Criando matrizes

```cpp
Matrix<double> Z(3, 3);                     // 3x3 zerada

Matrix<double> A = {{1, 2, 3},
                    {4, 5, 6}};             // 2x3 direto com os valores

Matrix<double> v = {1, 2, 3};               // vetor coluna 3x1

double a[2][2] = {{1, 2}, {3, 4}};
Matrix<double> B(2, 2, &a[0][0]);           // a partir de um array do C

Matrix<double> I = Matrix<double>::identity(3);
```

> Parênteses passam **dimensões**; chaves passam **valores**: `Matrix<double> C(2, 3)` é 2x3 zerada, mas `Matrix<double> D{2, 3}` é o vetor coluna `(2, 3)`.

### Acesso aos elementos

```cpp
A(0, 1) = 5;          // linha 0, coluna 1
A[1][2] = 7;          // estilo array do C
double x = v(2);      // vetor: um índice só (serve para linha ou coluna)
```

Os índices começam em 0 e não há checagem de limites, como em arrays do C.

### Preenchimento

```cpp
Z.fill(7);                                  // tudo 7
Z.fill_rand(0, 10);                         // aleatórios em [0, 10]

static double dobro(double x, void* params){ return 2 * x; }
Z.apply(dobro, NULL);                       // aplica uma função a cada elemento
```

### Impressão

```cpp
A.print();                                  // 3 casas decimais
A.print(5);                                 // 5 casas decimais
std::cout << std::setprecision(2) << A;     // via cout
A.fprint(arquivo, 3);                       // em um FILE*
```

Saída de `A.print()`:

```
1.000	5.000	3.000	
4.000	5.000	7.000	
```

### Operações aritméticas

```cpp
Matrix<double> C = A + B;      // soma
Matrix<double> D = A - B;      // subtração
Matrix<double> E = A * B;      // produto matricial
Matrix<double> F = A % B;      // produto de Hadamard (elemento a elemento)
Matrix<double> G = 2.0 * A;    // produto por escalar (também A * 2.0 e A / 2.0)
Matrix<double> H = -A;         // negação
Matrix<double> P = (A ^ 3);    // potência
A += B;  A *= 2.0;             // versões compostas: += -= *= %= /= ^=
```

> O `^` e o `|` têm precedência **menor** que `+` e `*`. Use parênteses: `(A ^ 2) + B`, `(A | b) * x`.

### Operações de álgebra linear

```cpp
Matrix<double> T  = ~A;                    // transposta (o mesmo que A.transp())
Matrix<double> Ab = A | b;                 // [A | b] (o mesmo que hstack(A, b))
Matrix<double> V  = Matrix<double>::vstack(A, B);

double d   = A.det();                      // NAN se a matriz não for quadrada
size_t r   = A.rank();
Matrix<double> Ai = A.inv();
Matrix<double> R  = (A | b).rref();        // escalona [A | b]
double p   = u.dot(v);                     // produto interno
```

### Tratamento de erros

Os métodos que alteram a matriz retornam `cmatrix_error`. Os operadores e os métodos que geram uma matriz nova devolvem uma matriz vazia com o erro guardado, e avisam no `std::cerr`:

```cpp
Matrix<double> C = A * B;
if(C.error() != CMATRIX_OK)
    printf("falhou: %s\n", cmatrix_strerror(C.error()));
```

### Liberação de memória

Não é necessária: a matriz é liberada automaticamente quando a variável sai do escopo. Para liberar antes, atribua uma matriz vazia:

```cpp
A = Matrix<double>();
```

---

## Exemplo completo

```cpp
#include "cppMatrix.hpp"

int main(){
    std::cout << std::setprecision(3);

    Matrix<double> A = {{2, 1},
                        {1, 3}};
    Matrix<double> B = {{1, 0},
                        {4, 1}};

    std::cout << "A * B\n"           << A * B;
    std::cout << "A % B\n"           << A % B;
    std::cout << "~A\n"              << ~A;
    printf("det(A) = %g, rank(A) = %zu\n\n", A.det(), A.rank());
    std::cout << "inversa de A\n"    << A.inv();

    // resolve A x = b
    Matrix<double> b = {5, 7};
    Matrix<double> x = (A | b).rref().getCol(2);
    std::cout << "x\n" << x;

    return 0;
}
```

```bash
g++ -std=c++11 -O2 main.cpp -o main && ./main
```

---

## Exemplo: regressão por mínimos quadrados

O arquivo `exemplos/regressao.cpp` ajusta `y ≈ c0·g0(x) + c1·g1(x) + ...` para qualquer base de funções, resolvendo as equações normais `AᵀA c = Aᵀy`:

```cpp
vector<fn_t> g = {
    [](double){ return 1.0; },
    [](double x){ return x; },
    [](double x){ return x*x; }        // regressão quadrática
};

Matrix<double> c = least_squares(x, y, g);
```

Formato da entrada (`in.txt`): o número de pontos, depois os valores de x, depois os valores de y.

```
10
1 2 3 4 5 6 7 8 9 10
2.108 1.087 0.769 0.627 1.695 2.929 4.733 6.875 9.741 12.905
```

```bash
./regressao < in.txt
```

```
3.411967	
-1.673186	
0.263311	
```

Ou seja, `y ≈ 3.412 − 1.673x + 0.263x²`. Se a solução não for única (menos valores distintos de x do que funções na base), o programa avisa e devolve a solução com as variáveis livres em zero.

---

## Referência da API

### Tipos disponíveis

| Tipo | Equivale a |
|---|---|
| `Matrix<T>` | matriz de qualquer tipo numérico `T` |
| `cmatrix_int` | `Matrix<int>` |
| `cmatrix_float` | `Matrix<float>` |
| `cmatrix_double` | `Matrix<double>` |
| `cmatrix_error` | enum de códigos de erro |

### Construtores

| Construtor | Descrição |
|---|---|
| `Matrix()` | matriz vazia 0x0 |
| `Matrix(m, n)` | m x n zerada |
| `Matrix(m, n, ptr)` | m x n copiando `m*n` valores de `ptr` |
| `Matrix({{...}, {...}})` | a partir de uma lista de linhas |
| `Matrix({a, b, c})` | vetor coluna |
| `Matrix<T>::identity(n)` | identidade n x n |
| `Matrix<T>::diag(v)` | matriz diagonal a partir de um vetor ou da diagonal de uma quadrada |
| `Matrix<T>::hstack(A, B)` | `[A \| B]` |
| `Matrix<T>::vstack(A, B)` | `[A ; B]` |

### Operadores

| Operador | Descrição |
|---|---|
| `A(i, j)`, `A[i][j]`, `v(k)` | acesso a elementos |
| `A + B`, `A - B` | soma e subtração |
| `A * B` | produto matricial |
| `A % B` | produto de Hadamard |
| `k * A`, `A * k`, `A / k` | produto e divisão por escalar |
| `-A` | negação |
| `A ^ n` | potência (exponenciação rápida) |
| `~A` | transposta |
| `A \| B` | concatenação horizontal |
| `+= -= *= %= /= ^=` | versões compostas |
| `==`, `!=` | comparação com tolerância `eps` |
| `os << A`, `is >> A` | saída e entrada |

### Métodos

| Método | Retorno | Descrição |
|---|---|---|
| `rows()`, `cols()` | `size_t` | dimensões |
| `error()` | `cmatrix_error` | erro da operação que gerou a matriz |
| `print(prec = 3)` | `cmatrix_error` | imprime no `cout` |
| `fprint(FILE*, prec = 3)` | `cmatrix_error` | imprime em arquivo |
| `fill(v)` | `cmatrix_error` | preenche com `v` |
| `fill_rand(min, max, only_int = 0)` | `cmatrix_error` | preenche com aleatórios |
| `apply(func, params)` | `cmatrix_error` | aplica `T func(T, void*)` a cada elemento |
| `reshape(m, n)` | `cmatrix_error` | muda as dimensões mantendo os dados |
| `swapRows(i, j)`, `swapCols(i, j)` | `cmatrix_error` | troca linhas ou colunas |
| `setRow(v, i)`, `setCol(v, j)` | `cmatrix_error` | substitui uma linha ou coluna |
| `transp()` | `Matrix` | transposta |
| `pow(n)` | `Matrix` | potência |
| `slice(i0, i1, j0, j1)` | `Matrix` | submatriz (índices inclusivos) |
| `getRow(i)`, `getCol(j)` | `Matrix` | uma linha ou coluna |
| `ref(FILE* passos = NULL)` | `Matrix` | forma escalonada |
| `rref(FILE* passos = NULL)` | `Matrix` | forma escalonada reduzida (ponto flutuante) |
| `inv()` | `Matrix` | inversa (ponto flutuante) |
| `det()` | `double` | determinante (`NAN` se não for quadrada) |
| `rank()` | `size_t` | posto |
| `dot(B)` | `double` | produto interno (`NAN` se os tamanhos diferirem) |
| `atLeast(v)` | `int` | 1 se todos os elementos forem `>= v` |

### Códigos de erro

| Código | Significado |
|---|---|
| `CMATRIX_OK` | sucesso |
| `CMATRIX_NULL_POINTER` | ponteiro nulo |
| `CMATRIX_ALLOC_ERROR` | falha de alocação |
| `CMATRIX_DIMENSION_MISMATCH` | dimensões incompatíveis |
| `CMATRIX_NOT_SQUARE` | a operação exige matriz quadrada |
| `CMATRIX_SINGULAR_MATRIX` | matriz singular |
| `CMATRIX_INCOMPATIBLE_RESHAPE` | número de elementos diferente no `reshape` |
| `CMATRIX_INVALID_DIAG_INPUT` | entrada inválida para `diag` |
| `CMATRIX_INDEX_OUT_OF_RANGE` | índice fora do intervalo |

`cmatrix_strerror(e)` devolve a descrição de um código em texto.

---

## FAQ

**P: Preciso liberar a memória das matrizes?** R: Não. O destrutor libera tudo quando a variável sai do escopo, inclusive as matrizes temporárias das contas.

**P: Por que `rref` e `inv` não compilam com `Matrix<int>`?** R: Essas operações dividem, então só fazem sentido em ponto flutuante. Um `static_assert` impede o uso com inteiros em tempo de compilação.

**P: Por que `det()` retorna `double` mesmo em `Matrix<int>`?** R: Para a divisão do escalonamento não truncar o resultado e para poder devolver `NAN` quando a matriz não é quadrada. Teste com `isnan(d)`, nunca com `d == NAN`.

**P: Como sei se uma operação falhou?** R: Métodos que alteram a matriz retornam `cmatrix_error`. Operadores devolvem uma matriz vazia; confira com `C.error() != CMATRIX_OK`.

**P: Posso usar `Matrix<uint8_t>`?** R: Sim. A impressão e a leitura tratam tipos de 1 byte como números, não como caracteres. Cuidado apenas com estouro: contas acima de 255 dão a volta.

**P: `A(i, j)` confere os limites?** R: Não, assim como arrays do C. Índices fora da matriz acessam memória inválida.

---

## Contribuindo

1. Faça um fork do repositório.
2. Crie uma branch para a sua alteração: `git checkout -b minha-melhoria`.
3. Faça commit das mudanças: `git commit -m "Descreve a melhoria"`.
4. Envie para o seu fork: `git push origin minha-melhoria`.
5. Abra um Pull Request.

---

*Feito por [glauc73](https://github.com/glauc73).*
