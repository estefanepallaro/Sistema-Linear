/*
 * matriz_esparsa.h -- TAD matriz esparsa: uma lista encadeada por linha,
 * so com os elementos nao nulos. Uma linha vazia (NULL) e uma linha nula.
 *
 * Todas as funcoes que devolvem MatrizEsparsa* devolvem NULL em caso de
 * erro (dimensao invalida, falta de memoria, NaN/Inf). Toda matriz criada
 * deve ser liberada com matriz_liberar.
 */
#ifndef MATRIZ_ESPARSA_H
#define MATRIZ_ESPARSA_H

#include <stddef.h>

#include "comum.h"
#include "lista.h"

/* linhas[i] aponta para a lista da linha i (veja lista.h).
 * Altere a matriz so pelas funcoes deste componente ou de sistema_linear. */
typedef struct {
    int num_linhas;
    int num_colunas;
    No **linhas;
} MatrizEsparsa;

/* Matriz nula m x n: nenhuma linha tem nos. Memoria O(m), nao O(m*n). */
MatrizEsparsa *matriz_criar(int num_linhas, int num_colunas);

/* Libera tudo e faz *pm = NULL (evita ponteiro pendurado). Aceita NULL. */
void matriz_liberar(MatrizEsparsa **pm);

/* a_ij <- valor: insere, atualiza ou (se valor == 0) remove o no.
 * ERRO_ARGUMENTO se (i,j) esta fora da matriz ou valor e NaN/Inf. */
Status matriz_definir(MatrizEsparsa *m, int i, int j, double valor);

/* *valor <- a_ij (0.0 se o no nao existe). */
Status matriz_obter(const MatrizEsparsa *m, int i, int j, double *valor);

/* Numero de elementos nao nulos armazenados. */
size_t matriz_nnz(const MatrizEsparsa *m);

/* Matriz esparsa a partir de um vetor denso m x n (por linhas). */
MatrizEsparsa *matriz_de_densa(int m, int n, const double *a);

MatrizEsparsa *matriz_identidade(int n);

/* C = A + lambda*B, linha a linha, por FUSAO DE LISTAS. */
MatrizEsparsa *matriz_combinar(const MatrizEsparsa *A, double lambda,
                               const MatrizEsparsa *B);

/* [A | b]: copia de A com b como coluna extra (indice num_colunas). */
MatrizEsparsa *matriz_aumentada(const MatrizEsparsa *A, const double *b);

/* ||A||_inf = maior soma de |a_ij| numa linha. */
double matriz_norma_inf(const MatrizEsparsa *m);

/* r = b - A x com soma compensada (b == NULL vale como vetor nulo).
 * Devolve ||r||_inf. */
double matriz_residuo(const MatrizEsparsa *A, const double *b,
                      const double *x, double *r);

/* y = A x */
void matriz_vezes_vetor(const MatrizEsparsa *A, const double *x, double *y);

/* Imprime em forma densa; '.' marca um zero que NAO esta armazenado.
 * Se coluna_barra >= 0, imprime '|' antes dessa coluna (matriz aumentada). */
void matriz_imprimir(const MatrizEsparsa *m, int coluna_barra);

#endif
