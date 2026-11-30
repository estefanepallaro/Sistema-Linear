/*
 * sistema_linear.h -- resolucao de A x = b (A m x n, qualquer formato)
 * por eliminacao de Gauss-Jordan com pivoteamento parcial sobre a matriz
 * esparsa, com classificacao do sistema e refinamento iterativo.
 */
#ifndef SISTEMA_LINEAR_H
#define SISTEMA_LINEAR_H

#include "comum.h"
#include "matriz_esparsa.h"

/* Classificacao do sistema, com a nomenclatura usual. */
typedef enum {
    SPD,  /* possivel e determinado:   uma unica solucao  */
    SPI,  /* possivel e indeterminado: infinitas solucoes */
    SI    /* impossivel:               nenhuma solucao    */
} TipoSistema;

/* Solucao geral (SPD ou SPI):  x = xp + t1*v1 + ... + td*vd,  ti reais,
 * com xp = x e v1..vd a base do nucleo. */
typedef struct {
    TipoSistema tipo;
    int num_incognitas;
    int posto;               /* posto (rank) numerico de A                       */
    double *x;               /* solucao (SPD) ou solucao particular com as
                                variaveis livres = 0 (SPI); NULL se SI           */
    int dim_nucleo;          /* num_incognitas - posto                           */
    int *colunas_livres;     /* indice de cada variavel livre [dim_nucleo]       */
    double *nucleo;          /* base do nucleo de A; o vetor k ocupa
                                nucleo[k*num_incognitas ... +num_incognitas-1]   */
    double residuo_relativo; /* ||b - Ax|| / (||A|| ||x|| + ||b||), norma infinito */
    double residuo_nucleo;   /* maior ||Av|| / (||A|| ||v||) na base do nucleo   */
    int refinamentos;        /* passos de refinamento iterativo aceitos          */
} Solucao;

/*
 * Resolve A x = b e classifica o sistema. A nao e alterada.
 * 's' nao precisa estar inicializada; depois da chamada, chame SEMPRE
 * solucao_liberar(s), mesmo que o retorno seja um erro.
 */
Status sistema_resolver(const MatrizEsparsa *A, const double *b, Solucao *s);

/* Deixa a solucao vazia, sem liberar nada (use antes do primeiro uso). */
void solucao_zerar(Solucao *s);

/* Libera os vetores e zera a solucao. Pode ser chamada mais de uma vez. */
void solucao_liberar(Solucao *s);

/* (v - base) pertence ao nucleo calculado, com tolerancia relativa 'tol'?
 * Com base = s->x responde "v e solucao do sistema?"; com base = NULL,
 * "v esta no nucleo de A?". NULL vale como vetor nulo. */
int solucao_nucleo_contem(const Solucao *s, const double *v,
                          const double *base, double tol);

#endif
