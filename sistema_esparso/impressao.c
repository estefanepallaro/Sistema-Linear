/*
 * impressao.c -- saida em texto.
 */
#include "impressao.h"

#include <math.h>
#include <stdio.h>

void imprimir_numero(double v)
{
    if (fabs(v) < 1e9) {
        for (int q = 1; q <= 100; q++) {
            double p = round(v * q);
            if (fabs(v - p / q) <= 1e-10 * (fabs(v) > 1.0 ? fabs(v) : 1.0)) {
                if (p == 0.0)
                    p = 0.0;                      /* evita imprimir "-0" */
                if (q == 1)
                    printf("%.0f", p);
                else
                    printf("%.0f/%d", p, q);
                return;
            }
        }
    }
    printf("%.10g", v);
}

void imprimir_vetor(const double *v, int n)
{
    printf("(");
    for (int j = 0; j < n; j++) {
        if (j > 0)
            printf(", ");
        imprimir_numero(v != NULL ? v[j] : 0.0);
    }
    printf(")");
}

void imprimir_sistema(const MatrizEsparsa *A, const double *b)
{
    MatrizEsparsa *M = matriz_aumentada(A, b);
    printf("  [A | b]: %dx%d, %zu nao nulos em A  ('.' = zero nao armazenado)\n",
           A->num_linhas, A->num_colunas, matriz_nnz(A));
    matriz_imprimir(M, A->num_colunas);
    matriz_liberar(&M);
}

void solucao_imprimir(const Solucao *s)
{
    int n = s->num_incognitas;

    if (s->tipo == SI) {
        printf("  Resultado: SI -- sistema impossivel (posto de A = %d)\n", s->posto);
        return;
    }
    if (s->tipo == SPD) {
        printf("  Resultado: SPD (posto %d)  x = ", s->posto);
        imprimir_vetor(s->x, n);
        printf("\n");
    } else {
        printf("  Resultado: SPI (posto %d), variavel(is) livre(s):", s->posto);
        for (int k = 0; k < s->dim_nucleo; k++)
            printf(" x%d", s->colunas_livres[k] + 1);
        printf("\n             x = xp");
        for (int k = 0; k < s->dim_nucleo; k++)
            printf(" + t%d*v%d", k + 1, k + 1);
        printf("\n             xp = ");
        imprimir_vetor(s->x, n);
        for (int k = 0; k < s->dim_nucleo; k++) {
            printf("\n             v%d = ", k + 1);
            imprimir_vetor(&s->nucleo[(size_t)k * (size_t)n], n);
        }
        printf("\n");
    }
    printf("  residuo relativo = %.1e", s->residuo_relativo);
    if (s->dim_nucleo > 0)
        printf(";  ||Av||/(||A|| ||v||) = %.1e", s->residuo_nucleo);
    if (s->refinamentos > 0)
        printf(";  refinamentos aceitos: %d", s->refinamentos);
    printf("\n");
}

void cabecalho(const char *referencia, const char *descricao)
{
    printf("\n--------------------------------------------------------------------\n");
    printf("%s\n  %s\n", referencia, descricao);
}
