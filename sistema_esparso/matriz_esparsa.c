/*
 * matriz_esparsa.c -- implementacao do TAD matriz esparsa.
 */
#include "matriz_esparsa.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

MatrizEsparsa *matriz_criar(int num_linhas, int num_colunas)
{
    MatrizEsparsa *m;

    if (num_linhas <= 0 || num_colunas <= 0)
        return NULL;
    m = malloc(sizeof *m);
    if (m == NULL)
        return NULL;
    m->linhas = alocar((size_t)num_linhas, sizeof *m->linhas);
    if (m->linhas == NULL) {
        free(m);
        return NULL;
    }
    for (int i = 0; i < num_linhas; i++)
        m->linhas[i] = NULL;
    m->num_linhas = num_linhas;
    m->num_colunas = num_colunas;
    return m;
}

void matriz_liberar(MatrizEsparsa **pm)
{
    MatrizEsparsa *m;

    if (pm == NULL || *pm == NULL)
        return;
    m = *pm;
    for (int i = 0; i < m->num_linhas; i++)
        lista_liberar(m->linhas[i]);
    free(m->linhas);
    free(m);
    *pm = NULL;
}

static int indice_valido(const MatrizEsparsa *m, int i, int j)
{
    return m != NULL && i >= 0 && i < m->num_linhas && j >= 0 && j < m->num_colunas;
}

Status matriz_definir(MatrizEsparsa *m, int i, int j, double valor)
{
    No **elo;

    if (!indice_valido(m, i, j) || !isfinite(valor))
        return ERRO_ARGUMENTO;

    elo = &m->linhas[i];
    while (*elo != NULL && (*elo)->coluna < j)
        elo = &(*elo)->prox;

    if (*elo != NULL && (*elo)->coluna == j) {
        if (valor == 0.0)
            no_remover(elo);
        else
            (*elo)->valor = valor;
        return OK;
    }
    if (valor == 0.0)
        return OK;                       /* zero nao ocupa memoria */
    {
        No *novo = no_criar(j, valor, *elo);
        if (novo == NULL)
            return ERRO_MEMORIA;
        *elo = novo;
    }
    return OK;
}

Status matriz_obter(const MatrizEsparsa *m, int i, int j, double *valor)
{
    const No *p;

    if (!indice_valido(m, i, j) || valor == NULL)
        return ERRO_ARGUMENTO;
    p = m->linhas[i];
    while (p != NULL && p->coluna < j)
        p = p->prox;
    *valor = (p != NULL && p->coluna == j) ? p->valor : 0.0;
    return OK;
}

size_t matriz_nnz(const MatrizEsparsa *m)
{
    size_t total = 0;
    if (m == NULL)
        return 0;
    for (int i = 0; i < m->num_linhas; i++)
        for (const No *p = m->linhas[i]; p != NULL; p = p->prox)
            total++;
    return total;
}

MatrizEsparsa *matriz_de_densa(int m, int n, const double *a)
{
    MatrizEsparsa *M;

    if (a == NULL)
        return NULL;
    M = matriz_criar(m, n);
    if (M == NULL)
        return NULL;
    for (int i = 0; i < m; i++) {
        No **fim = &M->linhas[i];
        for (int j = 0; j < n; j++) {
            double v = a[(size_t)i * (size_t)n + (size_t)j];
            if (!isfinite(v)) {
                matriz_liberar(&M);
                return NULL;
            }
            if (v == 0.0)
                continue;
            *fim = no_criar(j, v, NULL);
            if (*fim == NULL) {
                matriz_liberar(&M);
                return NULL;
            }
            fim = &(*fim)->prox;
        }
    }
    return M;
}

MatrizEsparsa *matriz_identidade(int n)
{
    MatrizEsparsa *I = matriz_criar(n, n);
    if (I == NULL)
        return NULL;
    for (int i = 0; i < n; i++) {
        I->linhas[i] = no_criar(i, 1.0, NULL);
        if (I->linhas[i] == NULL) {
            matriz_liberar(&I);
            return NULL;
        }
    }
    return I;
}

MatrizEsparsa *matriz_combinar(const MatrizEsparsa *A, double lambda,
                               const MatrizEsparsa *B)
{
    MatrizEsparsa *C;

    if (A == NULL || B == NULL || !isfinite(lambda) ||
        A->num_linhas != B->num_linhas || A->num_colunas != B->num_colunas)
        return NULL;
    C = matriz_criar(A->num_linhas, A->num_colunas);
    if (C == NULL)
        return NULL;
    for (int i = 0; i < A->num_linhas; i++) {
        if (lista_copiar(A->linhas[i], &C->linhas[i]) == NULL ||
            lista_somar_multiplo(&C->linhas[i], B->linhas[i], lambda) != OK) {
            matriz_liberar(&C);
            return NULL;
        }
    }
    return C;
}

MatrizEsparsa *matriz_aumentada(const MatrizEsparsa *A, const double *b)
{
    int n;
    MatrizEsparsa *M;

    if (A == NULL || b == NULL || A->num_colunas == INT_MAX)
        return NULL;
    n = A->num_colunas;
    M = matriz_criar(A->num_linhas, n + 1);
    if (M == NULL)
        return NULL;
    for (int i = 0; i < A->num_linhas; i++) {
        No **fim = lista_copiar(A->linhas[i], &M->linhas[i]);
        if (fim == NULL) {
            matriz_liberar(&M);
            return NULL;
        }
        if (b[i] != 0.0) {
            *fim = no_criar(n, b[i], NULL);
            if (*fim == NULL) {
                matriz_liberar(&M);
                return NULL;
            }
        }
    }
    return M;
}

double matriz_norma_inf(const MatrizEsparsa *m)
{
    double maior = 0.0;
    for (int i = 0; i < m->num_linhas; i++) {
        double soma = 0.0;
        for (const No *p = m->linhas[i]; p != NULL; p = p->prox)
            soma += fabs(p->valor);
        if (soma > maior)
            maior = soma;
    }
    return maior;
}

/*
 * Devolve  bi - soma_j a_ij * x_j  com o algoritmo "Dot2" (Ogita, Rump e
 * Oishi, 2005): o erro de cada produto e obtido EXATAMENTE com fma e o de
 * cada soma com o TwoSum de Knuth; esses erros sao acumulados a parte e
 * somados no fim. O resultado e tao bom quanto se fosse calculado com o
 * dobro da precisao do double -- e isso que torna o refinamento util.
 * (Nao compile com -ffast-math: ele desfaz estas contas.)
 */
static double residuo_linha(const No *linha, const double *x, double bi)
{
    double s = bi, erro = 0.0;
    for (; linha != NULL; linha = linha->prox) {
        double a = -linha->valor;
        double xj = x[linha->coluna];
        double p = a * xj;
        double ep = fma(a, xj, -p);            /* a*xj == p + ep, exato   */
        double t = s + p;
        double z = t - s;
        double es = (s - (t - z)) + (p - z);   /* s + p == t + es, exato  */
        s = t;
        erro += ep + es;
    }
    return s + erro;
}

double matriz_residuo(const MatrizEsparsa *A, const double *b,
                      const double *x, double *r)
{
    double maior = 0.0;
    for (int i = 0; i < A->num_linhas; i++) {
        r[i] = residuo_linha(A->linhas[i], x, b != NULL ? b[i] : 0.0);
        if (fabs(r[i]) > maior)
            maior = fabs(r[i]);
    }
    return maior;
}

void matriz_vezes_vetor(const MatrizEsparsa *A, const double *x, double *y)
{
    for (int i = 0; i < A->num_linhas; i++)
        y[i] = -residuo_linha(A->linhas[i], x, 0.0);
}

void matriz_imprimir(const MatrizEsparsa *m, int coluna_barra)
{
    if (m == NULL) {
        printf("    (matriz nula)\n");
        return;
    }
    for (int i = 0; i < m->num_linhas; i++) {
        const No *p = m->linhas[i];
        printf("  ");
        for (int j = 0; j < m->num_colunas; j++) {
            if (j == coluna_barra)
                printf("  |");
            if (p != NULL && p->coluna == j) {
                printf(" %8.4g", p->valor);
                p = p->prox;
            } else {
                printf(" %8s", ".");
            }
        }
        printf("\n");
    }
}
