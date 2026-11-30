/*
 * lista.c -- no, lista ordenada e fusao de listas.
 */
#include "lista.h"

#include <math.h>
#include <stdlib.h>

No *no_criar(int coluna, double valor, No *prox)
{
    No *novo = malloc(sizeof *novo);
    if (novo != NULL) {
        novo->coluna = coluna;
        novo->valor = valor;
        novo->prox = prox;
    }
    return novo;
}

void no_remover(No **elo)
{
    No *morto = *elo;
    *elo = morto->prox;
    free(morto);
}

void lista_liberar(No *p)
{
    while (p != NULL) {
        No *prox = p->prox;
        free(p);
        p = prox;
    }
}

No **lista_copiar(const No *origem, No **destino)
{
    No **fim = destino;
    *destino = NULL;
    for (; origem != NULL; origem = origem->prox) {
        *fim = no_criar(origem->coluna, origem->valor, NULL);
        if (*fim == NULL) {
            lista_liberar(*destino);
            *destino = NULL;
            return NULL;
        }
        fim = &(*fim)->prox;
    }
    return fim;
}

/*
 * As duas listas estao ordenadas por coluna, entao basta percorre-las juntas
 * uma unica vez, como o "merge" do merge sort:
 *   - coluna so no destino -> o no fica como esta;
 *   - coluna nas duas      -> soma; se o resultado e so ruido de
 *                             arredondamento (cancelamento), o no e REMOVIDO;
 *   - coluna so na fonte   -> cria um no novo (preenchimento, "fill-in").
 */
Status lista_somar_multiplo(No **destino, const No *fonte, double fator)
{
    No **elo = destino;

    if (fator == 0.0)
        return OK;

    for (; fonte != NULL; fonte = fonte->prox) {
        int c = fonte->coluna;
        double termo = fator * fonte->valor;
        if (!isfinite(termo))
            return ERRO_NUMERICO;

        while (*elo != NULL && (*elo)->coluna < c)   /* colunas so do destino */
            elo = &(*elo)->prox;

        if (*elo != NULL && (*elo)->coluna == c) {   /* coluna nas duas listas */
            double antigo = (*elo)->valor;
            double novo = antigo + termo;
            if (!isfinite(novo))
                return ERRO_NUMERICO;
            /* O resultado carrega um erro da ordem de eps*(|antigo|+|termo|);
             * algo menor que isso e indistinguivel de zero. */
            if (fabs(novo) <= TOL_RELATIVA * (fabs(antigo) + fabs(termo))) {
                no_remover(elo);
            } else {
                (*elo)->valor = novo;
                elo = &(*elo)->prox;
            }
        } else if (termo != 0.0) {                   /* coluna so na fonte */
            No *novo_no = no_criar(c, termo, *elo);
            if (novo_no == NULL)
                return ERRO_MEMORIA;
            *elo = novo_no;
            elo = &novo_no->prox;
        }
    }
    return OK;
}
