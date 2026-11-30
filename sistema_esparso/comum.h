/*
 * comum.h -- definicoes usadas por todos os componentes:
 * codigos de erro, tolerancia numerica e alocacao segura.
 */
#ifndef COMUM_H
#define COMUM_H

#include <float.h>
#include <stddef.h>

/* Tolerancia relativa basica: 16 unidades de arredondamento do double.
 * Toda decisao "isto e zero?" e feita RELATIVA a escala dos dados,
 * nunca com "valor == 0.0". */
#define TOL_RELATIVA (16.0 * DBL_EPSILON)

typedef enum {
    OK = 0,
    ERRO_MEMORIA,    /* malloc falhou                                            */
    ERRO_ARGUMENTO,  /* ponteiro nulo, indice fora da matriz, NaN/Inf na entrada */
    ERRO_NUMERICO    /* NaN/Inf apareceu durante as contas (escala extrema)      */
} Status;

/* Texto curto que descreve o status. */
const char *status_texto(Status s);

/* malloc de 'qtd' elementos de 'tam' bytes. Devolve NULL se qtd ou tam
 * forem 0, se qtd*tam estourar size_t ou se faltar memoria. */
void *alocar(size_t qtd, size_t tam);

/* Vetor de 'qtd' doubles, todos 0.0 (NULL se faltar memoria ou qtd == 0). */
double *vetor_zeros(size_t qtd);

/* max |v_i| */
double vetor_norma_inf(const double *v, int n);

#endif
