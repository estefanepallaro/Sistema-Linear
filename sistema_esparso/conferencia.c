/*
 * conferencia.c -- execucao e contagem dos casos de teste.
 */
#include "conferencia.h"

#include <stdio.h>
#include <stdlib.h>

#include "impressao.h"

static int g_casos = 0;
static int g_conferem = 0;

int conferencia_total(void) { return g_casos; }
int conferencia_ok(void)    { return g_conferem; }

void registrar(int confere)
{
    g_casos++;
    if (confere)
        g_conferem++;
    printf("  >> %s\n", confere ? "CONFERE" : "*** NAO CONFERE ***");
}

int checar(const char *descricao, int condicao)
{
    printf("  [%s] %s\n", condicao ? "ok" : "FALHOU", descricao);
    return condicao;
}

int conferir(const Solucao *s, TipoSistema tipo, int dim,
             const double *x_ref, const double *nucleo_ref)
{
    if (s->tipo != tipo)
        return 0;
    if (tipo == SI)
        return 1;
    if (s->dim_nucleo != dim ||
        !solucao_nucleo_contem(s, x_ref, s->x, TOL_CONFERENCIA))
        return 0;
    for (int k = 0; k < dim; k++)
        if (!solucao_nucleo_contem(s, &nucleo_ref[(size_t)k * (size_t)s->num_incognitas],
                                   NULL, TOL_CONFERENCIA))
            return 0;
    return 1;
}

static void imprimir_resposta(const CasoSistema *c)
{
    printf("  Livro:     ");
    if (c->tipo == SI) {
        printf("sistema impossivel\n");
        return;
    }
    printf("x = ");
    imprimir_vetor(c->x, c->n);
    for (int k = 0; k < c->dim_nucleo; k++) {
        printf(" + t%d*", k + 1);
        imprimir_vetor(&c->nucleo[(size_t)k * (size_t)c->n], c->n);
    }
    printf("\n");
}

void executar_caso(const CasoSistema *c)
{
    MatrizEsparsa *A = matriz_de_densa(c->m, c->n, c->A);
    double *zeros = NULL;
    const double *b = c->b;
    Solucao s;
    Status st = ERRO_MEMORIA;

    solucao_zerar(&s);
    cabecalho(c->referencia, c->descricao);
    if (b == NULL) {
        zeros = vetor_zeros((size_t)c->m);
        b = zeros;
    }
    if (A != NULL && b != NULL) {
        imprimir_sistema(A, b);
        st = sistema_resolver(A, b, &s);
    }
    if (st == OK) {
        solucao_imprimir(&s);
        imprimir_resposta(c);
    } else {
        printf("  erro: %s\n", status_texto(st));
    }
    registrar(st == OK && conferir(&s, c->tipo, c->dim_nucleo, c->x, c->nucleo));
    solucao_liberar(&s);
    matriz_liberar(&A);
    free(zeros);
}
