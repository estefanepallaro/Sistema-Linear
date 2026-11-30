/*
 * lista.h -- uma linha da matriz esparsa: lista simplesmente encadeada,
 * em ordem estritamente crescente de coluna e sem valores 0.0.
 *
 * Varias funcoes recebem um "elo" (No **): o endereco do ponteiro que
 * aponta para um no -- a cabeca da lista ou o campo prox de outro no.
 * Assim inserir/remover funciona igual no inicio e no meio da lista.
 */
#ifndef LISTA_H
#define LISTA_H

#include "comum.h"

/* Um no guarda UM elemento NAO NULO de uma linha. */
typedef struct No {
    int coluna;
    double valor;
    struct No *prox;
} No;

/* Novo no ja encadeado antes de 'prox'. NULL se faltar memoria. */
No *no_criar(int coluna, double valor, No *prox);

/* Remove e libera o no apontado por *elo; depois, *elo aponta para o seguinte. */
void no_remover(No **elo);

/* Libera a lista inteira (aceita NULL). */
void lista_liberar(No *p);

/* Copia 'origem' em *destino. Devolve o endereco do ultimo elo (onde se
 * pode pendurar mais um no) ou NULL se faltou memoria; nesse caso a copia
 * parcial ja foi liberada e *destino == NULL. */
No **lista_copiar(const No *origem, No **destino);

/*
 * FUSAO DE LISTAS:  destino <- destino + fator * fonte   em O(|destino| + |fonte|).
 *
 * 'destino' e um elo, entao a fusao pode comecar no meio de uma lista.
 * Pre-condicao: fonte e destino sao listas diferentes.
 * Se faltar memoria (ERRO_MEMORIA) ou houver estouro (ERRO_NUMERICO), a
 * lista continua bem formada, mas a conta fica incompleta: quem chamou
 * deve descartar a matriz.
 */
Status lista_somar_multiplo(No **destino, const No *fonte, double fator);

#endif
