/*
 * testes.c -- verificacoes que nao vem do livro.
 */
#include "testes.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "conferencia.h"
#include "impressao.h"
#include "matriz_esparsa.h"
#include "sistema_linear.h"

/* Pivo minusculo: sem pivoteamento a resposta sai completamente errada. */
static const double A_PIVO[] = { 1e-20, 1,   1, 1 };
static const double b_PIVO[] = { 1, 2 };
static const double x_PIVO[] = { 1, 1 };

static const CasoSistema CASO_PIVO = {
    "Teste de estabilidade (nao e do livro)",
    "pivo minusculo: sem pivoteamento (base_code) sai x = (0, 1), errado",
    2, 2, A_PIVO, b_PIVO, SPD, 0, x_PIVO, NULL
};

static void teste_fusao(void)
{
    static const double a[]   = { 1, 0, 2,   0, 3, 0 };
    static const double b[]   = { 0, 1, -2,  4, 0, 0 };
    static const double esp[] = { 1, 1, 0,   4, 3, 0 };
    MatrizEsparsa *A = matriz_de_densa(2, 3, a);
    MatrizEsparsa *B = matriz_de_densa(2, 3, b);
    MatrizEsparsa *C = matriz_combinar(A, 1.0, B);
    MatrizEsparsa *Z = matriz_combinar(A, -1.0, A);
    int ok = (A != NULL && B != NULL && C != NULL && Z != NULL);

    cabecalho("Fusao de listas (nao e do livro)",
              "C = A + B: coluna so de um lado e copiada, comum e somada, "
              "cancelamento some");
    if (ok) {
        printf("  A (%zu nos):\n", matriz_nnz(A));
        matriz_imprimir(A, -1);
        printf("  B (%zu nos):\n", matriz_nnz(B));
        matriz_imprimir(B, -1);
        printf("  C = A + B (%zu nos; 2 + (-2) na posicao (1,3) virou zero e o no saiu):\n",
               matriz_nnz(C));
        matriz_imprimir(C, -1);
        printf("  A - A tem %zu nos\n", matriz_nnz(Z));
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 3; j++) {
                double v;
                if (matriz_obter(C, i, j, &v) != OK || v != esp[i * 3 + j])
                    ok = 0;
            }
        ok = ok && matriz_nnz(C) == 4 && matriz_nnz(Z) == 0;
    }
    registrar(ok);
    matriz_liberar(&A);
    matriz_liberar(&B);
    matriz_liberar(&C);
    matriz_liberar(&Z);
}

/* Sistema tridiagonal grande: mostra a economia de memoria da matriz esparsa. */
static void teste_esparso_grande(int n)
{
    MatrizEsparsa *A = matriz_criar(n, n);
    double *x_exato = vetor_zeros((size_t)n);
    double *b = vetor_zeros((size_t)n);
    Solucao s;
    Status st = ERRO_MEMORIA;
    int ok = 0;

    solucao_zerar(&s);
    cabecalho("Matriz esparsa grande (nao e do livro)",
              "tridiagonal n x n: 2 na diagonal, -1 ao lado; b = A x_exato");
    if (A != NULL && x_exato != NULL && b != NULL) {
        st = OK;
        for (int i = 0; i < n && st == OK; i++) {
            st = matriz_definir(A, i, i, 2.0);
            if (st == OK && i > 0)
                st = matriz_definir(A, i, i - 1, -1.0);
            if (st == OK && i + 1 < n)
                st = matriz_definir(A, i, i + 1, -1.0);
            x_exato[i] = (double)((i * 7) % 11) - 5.0;   /* inteiros em [-5, 5] */
        }
    }
    if (st == OK) {
        size_t nnz = matriz_nnz(A);
        double densos = (double)n * (double)(n + 1);
        matriz_vezes_vetor(A, x_exato, b);
        printf("  n = %d: matriz esparsa com %zu nos (%.1f KB)\n", n, nnz,
               (double)nnz * sizeof(No) / 1024.0);
        printf("  o base_code alocaria n(n+1) = %.0f nos (%.1f MB)\n", densos,
               densos * sizeof(No) / (1024.0 * 1024.0));
        st = sistema_resolver(A, b, &s);
    }
    if (st == OK && s.tipo == SPD) {
        double erro = 0.0;
        for (int i = 0; i < n; i++)
            if (fabs(s.x[i] - x_exato[i]) > erro)
                erro = fabs(s.x[i] - x_exato[i]);
        erro /= vetor_norma_inf(x_exato, n);
        printf("  Resultado: SPD (posto %d); erro relativo max|x - x_exato|/max|x_exato| = %.1e\n",
               s.posto, erro);
        printf("  residuo relativo = %.1e;  refinamentos aceitos: %d\n",
               s.residuo_relativo, s.refinamentos);
        ok = erro < 1e-8;
    } else {
        printf("  erro: %s\n", st != OK ? status_texto(st) : "classificacao inesperada");
    }
    registrar(ok);
    solucao_liberar(&s);
    matriz_liberar(&A);
    free(x_exato);
    free(b);
}

static void teste_robustez(void)
{
    MatrizEsparsa *A = matriz_criar(2, 2);
    MatrizEsparsa *nula = NULL;
    double b_nan[2] = { 1.0, NAN };
    double b_ok[2] = { 1.0, 1.0 };
    double v;
    Solucao s;
    int ok = 1;

    cabecalho("Seguranca de memoria e validacao (nao e do livro)",
              "entradas invalidas devem ser recusadas sem quebrar nem vazar");
    if (!checar("matriz_criar(2, 2)", A != NULL)) {
        registrar(0);
        return;
    }
    ok &= checar("matriz_criar(0, 3) e matriz_criar(3, -1) devolvem NULL",
                 matriz_criar(0, 3) == NULL && matriz_criar(3, -1) == NULL);
    matriz_liberar(&nula);
    matriz_liberar(NULL);
    ok &= checar("matriz_liberar aceita NULL", 1);
    ok &= checar("definir fora da matriz -> ERRO_ARGUMENTO",
                 matriz_definir(A, 2, 0, 1.0) == ERRO_ARGUMENTO &&
                 matriz_definir(A, 0, -1, 1.0) == ERRO_ARGUMENTO);
    ok &= checar("definir NaN ou Inf -> ERRO_ARGUMENTO",
                 matriz_definir(A, 0, 0, NAN) == ERRO_ARGUMENTO &&
                 matriz_definir(A, 0, 0, INFINITY) == ERRO_ARGUMENTO);
    ok &= checar("definir dois valores -> 2 nos",
                 matriz_definir(A, 0, 0, 5.0) == OK &&
                 matriz_definir(A, 1, 1, 7.0) == OK && matriz_nnz(A) == 2);
    ok &= checar("definir 0.0 remove o no (nao guarda zeros)",
                 matriz_definir(A, 0, 0, 0.0) == OK && matriz_nnz(A) == 1);
    ok &= checar("obter fora da matriz -> ERRO_ARGUMENTO",
                 matriz_obter(A, 5, 5, &v) == ERRO_ARGUMENTO);
    ok &= checar("resolver com NaN em b -> ERRO_ARGUMENTO",
                 sistema_resolver(A, b_nan, &s) == ERRO_ARGUMENTO);
    solucao_liberar(&s);
    ok &= checar("resolver com A == NULL -> ERRO_ARGUMENTO",
                 sistema_resolver(NULL, b_ok, &s) == ERRO_ARGUMENTO);
    solucao_liberar(&s);
    ok &= checar("resolver com solucao == NULL -> ERRO_ARGUMENTO",
                 sistema_resolver(A, b_ok, NULL) == ERRO_ARGUMENTO);
    ok &= checar("A = (0 0;0 7), b = (1,1): linha 0 = 1 -> SI",
                 sistema_resolver(A, b_ok, &s) == OK && s.tipo == SI && s.x == NULL);
    solucao_liberar(&s);
    solucao_liberar(&s);
    ok &= checar("solucao_liberar pode ser chamada duas vezes", 1);
    matriz_liberar(&A);
    ok &= checar("matriz_liberar anula o ponteiro do chamador", A == NULL);
    registrar(ok);
}

void testes_executar(void)
{
    executar_caso(&CASO_PIVO);
    teste_fusao();
    teste_esparso_grande(2000);
    teste_robustez();
}
