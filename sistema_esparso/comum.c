/*
 * comum.c -- codigos de erro e alocacao segura.
 */
#include "comum.h"

#include <math.h>
#include <stdint.h>
#include <stdlib.h>

const char *status_texto(Status s)
{
    switch (s) {
    case OK:             return "ok";
    case ERRO_MEMORIA:   return "memoria insuficiente";
    case ERRO_ARGUMENTO: return "argumento invalido";
    case ERRO_NUMERICO:  return "NaN/Inf durante o calculo";
    }
    return "status desconhecido";
}

void *alocar(size_t qtd, size_t tam)
{
    if (qtd == 0 || tam == 0 || qtd > SIZE_MAX / tam)
        return NULL;
    return malloc(qtd * tam);
}

double *vetor_zeros(size_t qtd)
{
    double *v = alocar(qtd, sizeof *v);
    if (v != NULL)
        for (size_t i = 0; i < qtd; i++)
            v[i] = 0.0;
    return v;
}

double vetor_norma_inf(const double *v, int n)
{
    double maior = 0.0;
    for (int i = 0; i < n; i++)
        if (fabs(v[i]) > maior)
            maior = fabs(v[i]);
    return maior;
}
