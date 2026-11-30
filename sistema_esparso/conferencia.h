/*
 * conferencia.h -- casos de teste: resolve um sistema, compara com a
 * resposta de referencia (o livro) e conta quantos casos conferem.
 */
#ifndef CONFERENCIA_H
#define CONFERENCIA_H

#include "sistema_linear.h"

/* Tolerancia para comparar o resultado calculado com a referencia. */
#define TOL_CONFERENCIA 1e-9

/* Um sistema A x = b com a resposta esperada. */
typedef struct {
    const char *referencia;     /* onde esta no livro                         */
    const char *descricao;
    int m, n;
    const double *A;            /* m x n, por linhas                          */
    const double *b;            /* m valores; NULL = sistema homogeneo        */
    TipoSistema tipo;           /* resposta esperada                          */
    int dim_nucleo;
    const double *x;            /* solucao (SPD) ou uma solucao (SPI);
                                   NULL = vetor nulo                          */
    const double *nucleo;       /* dim_nucleo vetores que geram o nucleo      */
} CasoSistema;

/* Mesmo tipo, mesma dimensao do nucleo, x_ref e solucao e cada vetor de
 * nucleo_ref esta no nucleo calculado. Com dimensoes iguais isso garante
 * que os dois conjuntos-solucao sao o mesmo. */
int conferir(const Solucao *s, TipoSistema tipo, int dim,
             const double *x_ref, const double *nucleo_ref);

/* Imprime o sistema, resolve, imprime a resposta e registra o resultado. */
void executar_caso(const CasoSistema *c);

/* Conta um caso e imprime CONFERE / NAO CONFERE. */
void registrar(int confere);

/* Imprime "[ok] descricao" ou "[FALHOU] descricao"; devolve a condicao. */
int checar(const char *descricao, int condicao);

int conferencia_total(void);   /* casos registrados        */
int conferencia_ok(void);      /* casos que conferiram     */

#endif
