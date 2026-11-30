/*
 * impressao.h -- saida em texto: numeros (como fracoes quando possivel),
 * vetores, sistemas aumentados e solucoes.
 */
#ifndef IMPRESSAO_H
#define IMPRESSAO_H

#include "matriz_esparsa.h"
#include "sistema_linear.h"

/* Imprime como fracao p/q (q <= 100) quando o valor e uma, senao em %g. */
void imprimir_numero(double v);

/* "(v1, v2, ...)"; v == NULL imprime o vetor nulo. */
void imprimir_vetor(const double *v, int n);

/* Imprime [A | b] com o numero de nao nulos de A. */
void imprimir_sistema(const MatrizEsparsa *A, const double *b);

/* Classificacao, solucao geral e residuos. */
void solucao_imprimir(const Solucao *s);

/* Separador + titulo de um caso. */
void cabecalho(const char *referencia, const char *descricao);

#endif
