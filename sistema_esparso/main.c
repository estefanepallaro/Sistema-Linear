/*
 * main.c -- programa principal.
 *
 * Resolve sistemas lineares A x = b com a matriz A guardada como MATRIZ
 * ESPARSA (uma lista encadeada por linha, so com os nao nulos) e confere
 * os resultados com o livro "Algebra Linear" de Sergio L. Zani (ICMC-USP).
 *
 * Componentes -- cada um usa apenas os que estao abaixo dele:
 *
 *   main.c
 *   exemplos_livro   sistemas do livro e as respostas dele
 *   testes           pivo pequeno, fusao, matriz grande, robustez
 *   conferencia      roda um caso, compara com a referencia e conta
 *   impressao        numeros como fracoes, vetores, sistemas, solucoes
 *   sistema_linear   Ax = b: pivoteamento parcial, SPD/SPI/SI, refinamento
 *   matriz_esparsa   TAD matriz: criar, definir, combinar, residuo
 *   lista            no, lista ordenada e FUSAO de listas
 *   comum            Status, tolerancia relativa, alocacao segura
 *
 * Compilar e executar:  make run
 *   (sem make: cc -std=c99 -Wall -Wextra -pedantic -O2 *.c -o sistema_esparso -lm)
 * Conferir a memoria:   make asan
 *   ou, no macOS:       leaks --atExit -- ./sistema_esparso
 *   ou, no Linux:       valgrind --leak-check=full ./sistema_esparso
 */
#include <stdio.h>
#include <stdlib.h>

#include "conferencia.h"
#include "exemplos_livro.h"
#include "testes.h"

int main(void)
{
    printf("Sistemas lineares Ax = b com matriz esparsa (listas encadeadas)\n");
    printf("Exemplos de 'Algebra Linear', Sergio L. Zani (ICMC-USP)\n");

    exemplos_livro_executar();
    testes_executar();

    printf("\n====================================================================\n");
    printf("Resumo: %d de %d casos conferem com a referencia.\n",
           conferencia_ok(), conferencia_total());
    return conferencia_ok() == conferencia_total() ? EXIT_SUCCESS : EXIT_FAILURE;
}
