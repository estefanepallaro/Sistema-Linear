/*
 * exemplos_livro.c -- dados e execucao dos exemplos do livro do Zani.
 */
#include "exemplos_livro.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "conferencia.h"
#include "impressao.h"
#include "matriz_esparsa.h"
#include "sistema_linear.h"

/* ========================================================================= */
/* Sistemas A x = b                                                          */
/* ========================================================================= */

/* Exemplo original do base_code.c */
static const double A_BASE[]  = { 2, 1, -1,   -3, -1, 2,   -2, 1, 2 };
static const double b_BASE[]  = { 1, 1, 6 };
static const double x_BASE[]  = { 1, 2, 3 };

/* Exemplo 3.4: 1 + x^2 = a*1 + b*(1+x) + c*(1+x+x^2) */
static const double A_3_4[]   = { 1, 1, 1,   0, 1, 1,   0, 0, 1 };
static const double b_3_4[]   = { 1, 0, 1 };
static const double x_3_4[]   = { 1, -1, 1 };

/* Exemplo 4.7: a(1,1,1) + b(1,1,0) + c(1,0,0) = 0 (os vetores sao as
 * colunas de A). O livro escreve "gamma = 0" na 3a equacao; a conta da
 * "alpha = 0", com a mesma conclusao: so a solucao trivial, logo l.i. */
static const double A_4_7[]   = { 1, 1, 1,   1, 1, 0,   1, 0, 0 };

/* Exemplo 4.10: a(1 0;0 1) + b(1 1;0 1) + c(0 1;0 0) = 0, uma equacao por
 * entrada da matriz 2x2 -> sistema 4x3 */
static const double A_4_10[]  = { 1, 1, 0,   0, 1, 1,   0, 0, 0,   1, 1, 0 };
static const double N_4_10[]  = { 1, -1, 1 };

/* Exemplo 5.29: U inter V em P3, p = a0 + a1 x + a2 x^2 + a3 x^3 com
 * p(0) = p(1) = p(-1) = 0 -> sistema 3x4; base x^3 - x */
static const double A_5_29[]  = { 1, 0, 0, 0,   1, 1, 1, 1,   1, -1, 1, -1 };
static const double N_5_29[]  = { 0, -1, 0, 1 };

/* Exemplo 5.31: coordenadas de (1,2,0) na base (1,1,1), (0,1,1), (0,0,1) */
static const double A_5_31[]  = { 1, 0, 0,   1, 1, 0,   1, 1, 1 };
static const double b_5_31[]  = { 1, 2, 0 };
static const double x_5_31[]  = { 1, 1, -2 };

/* Exemplo 5.32: 1 + x + x^2 = a*1 + b*x + c*(x^2 - x) */
static const double A_5_32[]  = { 1, 0, 0,   0, 1, -1,   0, 0, 1 };
static const double b_5_32[]  = { 1, 1, 1 };
static const double x_5_32[]  = { 1, 2, 1 };

/* Ex. Resolvido 7.5: AX = 0 com a11 = 0 */
static const double A_7_5[]   = { 0, 1, 0,   2, 1, 0,   1, 1, 4 };

/* Ex. Resolvido 7.6: AX = 0, A 4x4 de posto 2 */
static const double A_7_6[]   = { 1, 1, -1, 0,   2, 0, 1, 1,   3, 1, 0, 1,   0, -2, 3, 1 };
static const double N_7_6[]   = { -0.5, 1.5, 1, 0,   -0.5, 0.5, 0, 1 };

/* Ex. Resolvido 7.7: (x,y,z) esta em U = [(1,0,1),(1,2,0),(0,2,-1)]
 * se e somente se z = x - y/2 */
static const double A_7_7[]   = { 1, 1, 0,   0, 2, 2,   1, 0, -1 };
static const double b_7_7a[]  = { 1, 2, 0 };   /* 0 == 1 - 2/2: esta em U  */
static const double x_7_7a[]  = { 0, 1, 0 };   /* gamma = 0                */
static const double N_7_7[]   = { 1, -1, 1 };
static const double b_7_7b[]  = { 1, 2, 1 };   /* 1 != 1 - 2/2: nao esta   */

/* Ex. Resolvido 7.12, item 2: M_B^C v_C = v_B com v_B = (1,3,2) */
static const double A_7_12[]  = { 1, 0, 3,   1, 2, 0,   -1, 3, 1 };
static const double b_7_12[]  = { 1, 3, 2 };
static const double x_7_12[]  = { 1, 1, 0 };

/* Ex. Resolvido 8.37: nucleo de T(X) = AX - XA com A = (1 2; 0 1),
 * incognitas (a, b, c, d) de X = (a b; c d) */
static const double A_8_37[]  = { 0, 0, 2, 0,   -2, 0, 0, 2,   0, 0, 0, 0,   0, 0, -2, 0 };
static const double N_8_37[]  = { 1, 0, 0, 1,   0, 1, 0, 0 };

/* Ex. Resolvido 8.44: T(x,y,z) = (x - y, x - z, z - y) */
static const double A_8_44[]  = { 1, -1, 0,   1, 0, -1,   0, -1, 1 };
static const double N_8_44[]  = { 1, 1, 1 };

/* Ex. Resolvido 11.11: (T - 2I) u2 = u1 com u1 = (1,0,0,0) */
static const double A_11_11[] = { 0, 1, 1, 1,   0, 0, -1, -1,   0, 0, 1, -1,   0, 0, 0, 2 };
static const double b_11_11[] = { 1, 0, 0, 0 };
static const double x_11_11[] = { 0, 1, 0, 0 };
static const double N_11_11[] = { 1, 0, 0, 0 };

static const CasoSistema CASOS[] = {
    { "Exemplo do base_code.c",
      "o mesmo sistema 3x3 do codigo original",
      3, 3, A_BASE, b_BASE, SPD, 0, x_BASE, NULL },
    { "Exemplo 3.4 (p. 28)",
      "1 + x^2 = a*1 + b*(1+x) + c*(1+x+x^2) em P2?",
      3, 3, A_3_4, b_3_4, SPD, 0, x_3_4, NULL },
    { "Exemplo 4.7 (p. 36-37)",
      "(1,1,1), (1,1,0), (1,0,0) sao l.i.?  So a solucao trivial => l.i.",
      3, 3, A_4_7, NULL, SPD, 0, NULL, NULL },
    { "Exemplo 4.10 (p. 38)",
      "(1 0;0 1), (1 1;0 1), (0 1;0 0) sao l.i.?  Sistema 4x3; (a,-a,a) => l.d.",
      4, 3, A_4_10, NULL, SPI, 1, NULL, N_4_10 },
    { "Exemplo 5.29 (p. 51-52)",
      "U inter V em P3: p(0) = p(1) = p(-1) = 0.  Sistema 3x4; base: x^3 - x",
      3, 4, A_5_29, NULL, SPI, 1, NULL, N_5_29 },
    { "Exemplo 5.31 (p. 53-54)",
      "coordenadas de (1,2,0) na base (1,1,1), (0,1,1), (0,0,1)",
      3, 3, A_5_31, b_5_31, SPD, 0, x_5_31, NULL },
    { "Exemplo 5.32 (p. 54-55)",
      "coordenadas de 1 + x + x^2 na base 1, x, x^2 - x",
      3, 3, A_5_32, b_5_32, SPD, 0, x_5_32, NULL },
    { "Ex. Resolvido 7.5 (p. 70-71)",
      "AX = 0 com a11 = 0 (o base_code divide por zero aqui e devolve NaN)",
      3, 3, A_7_5, NULL, SPD, 0, NULL, NULL },
    { "Ex. Resolvido 7.6 (p. 71-72)",
      "AX = 0 com A 4x4 de posto 2: nucleo de dimensao 2",
      4, 4, A_7_6, NULL, SPI, 2, NULL, N_7_6 },
    { "Ex. Resolvido 7.7 (p. 73-74)",
      "(1,2,0) esta em U = [(1,0,1),(1,2,0),(0,2,-1)]?  z = x - y/2: sim",
      3, 3, A_7_7, b_7_7a, SPI, 1, x_7_7a, N_7_7 },
    { "Ex. Resolvido 7.7 (p. 73-74)",
      "(1,2,1) esta em U?  z != x - y/2: sistema impossivel",
      3, 3, A_7_7, b_7_7b, SI, 0, NULL, NULL },
    { "Ex. Resolvido 7.12 (p. 76-78)",
      "M_B^C v_C = v_B com v_B = (1,3,2): coordenadas de v na base C",
      3, 3, A_7_12, b_7_12, SPD, 0, x_7_12, NULL },
    { "Ex. Resolvido 8.37 (p. 95-97)",
      "nucleo de T(X) = AX - XA, A = (1 2;0 1): matrizes (a b;0 a)",
      4, 4, A_8_37, NULL, SPI, 2, NULL, N_8_37 },
    { "Ex. Resolvido 8.44 (p. 98-99)",
      "T(x,y,z) = (x-y, x-z, z-y) e automorfismo?  Nucleo != {0} => nao",
      3, 3, A_8_44, NULL, SPI, 1, NULL, N_8_44 },
    { "Ex. Resolvido 11.11 (p. 152-153)",
      "(T - 2I) u2 = u1 para completar a base de Jordan; solucoes (a,1,0,0)",
      4, 4, A_11_11, b_11_11, SPI, 1, x_11_11, N_11_11 },
};

/* ========================================================================= */
/* Matrizes de mudanca de base (inversas) e autovetores                      */
/* ========================================================================= */

/* Exemplo 6.1: M_B^C com B = {(1,0,1),(1,1,1),(1,1,2)} e C canonica */
static const double A_6_1[]    = { 1, 1, 1,   0, 1, 1,   1, 1, 2 };
static const double INV_6_1[]  = { 1, -1, 0,   1, 1, -1,   -1, 0, 1 };

/* Ex. Resolvido 7.12, item 1: M_C^B = (M_B^C)^(-1) (usa A_7_12) */
static const double INV_7_12[] = { 2.0 / 17, 9.0 / 17, -6.0 / 17,
                                   -1.0 / 17, 4.0 / 17, 3.0 / 17,
                                   5.0 / 17, -3.0 / 17, 2.0 / 17 };

/* Ex. Resolvido 9.7: T(x,y) = (y, 4x) */
static const double A_9_7[]    = { 0, 1,   4, 0 };
static const double L_9_7[]    = { -2, 2 };
static const double V_9_7[]    = { 1, -2,   1, 2 };

/* Ex. Resolvidos 10.12 e 10.13: T(x,y,z) = (x+z, y+z, x+y+2z) */
static const double A_10_13[]  = { 1, 0, 1,   0, 1, 1,   1, 1, 2 };
static const double L_10_13[]  = { 0, 1, 3 };
static const double V_10_13[]  = { 1, 1, -1,   1, -1, 0,   1, 1, 2 };

/*
 * Varios lados direitos: A X = I resolvido coluna a coluna (A x_j = e_j),
 * exatamente como o livro faz no Exemplo 6.1. A matriz e fatorada de novo a
 * cada coluna; para estes tamanhos isso e irrelevante.
 */
static void caso_inversa(const char *referencia, const char *descricao, int n,
                         const double *a, const double *inversa_livro)
{
    MatrizEsparsa *A = matriz_de_densa(n, n, a);
    double *e = vetor_zeros((size_t)n);
    double *X = vetor_zeros((size_t)n * (size_t)n);
    int ok = (A != NULL && e != NULL && X != NULL);

    cabecalho(referencia, descricao);
    if (ok) {
        printf("  A:\n");
        matriz_imprimir(A, -1);
    }
    for (int j = 0; ok && j < n; j++) {
        Solucao s;
        Status st;
        e[j] = 1.0;
        st = sistema_resolver(A, e, &s);
        e[j] = 0.0;
        if (st != OK || s.tipo != SPD) {
            printf("  coluna %d: %s\n", j + 1,
                   st != OK ? status_texto(st) : "A nao e invertivel");
            ok = 0;
        } else {
            for (int i = 0; i < n; i++)
                X[(size_t)i * (size_t)n + (size_t)j] = s.x[i];
        }
        solucao_liberar(&s);
    }
    if (ok) {
        printf("  Resultado (coluna j resolve A x = e_j):\n");
        for (int i = 0; i < n; i++) {
            printf("    ");
            imprimir_vetor(&X[(size_t)i * (size_t)n], n);
            printf("\n");
        }
        printf("  Livro:\n");
        for (int i = 0; i < n; i++) {
            printf("    ");
            imprimir_vetor(&inversa_livro[(size_t)i * (size_t)n], n);
            printf("\n");
        }
        for (size_t k = 0; k < (size_t)n * (size_t)n; k++) {
            double ref = inversa_livro[k];
            if (fabs(X[k] - ref) > TOL_CONFERENCIA * (fabs(ref) > 1.0 ? fabs(ref) : 1.0))
                ok = 0;
        }
    }
    registrar(ok);
    matriz_liberar(&A);
    free(e);
    free(X);
}

/*
 * Autovetores: (A - lambda I) v = 0. A matriz A - lambda I e montada com
 * matriz_combinar, isto e, pela FUSAO das listas de A com as de I.
 */
static void caso_autovetores(const char *referencia, const char *descricao, int n,
                             const double *a, int qtd, const double *lambdas,
                             const double *autovetores_livro)
{
    MatrizEsparsa *A = matriz_de_densa(n, n, a);
    MatrizEsparsa *I = matriz_identidade(n);
    double *zeros = vetor_zeros((size_t)n);

    cabecalho(referencia, descricao);
    if (A == NULL || I == NULL || zeros == NULL) {
        printf("  erro: %s\n", status_texto(ERRO_MEMORIA));
        registrar(0);
    } else {
        printf("  A:\n");
        matriz_imprimir(A, -1);
        for (int k = 0; k < qtd; k++) {
            MatrizEsparsa *B = matriz_combinar(A, -lambdas[k], I);
            const double *v_livro = &autovetores_livro[(size_t)k * (size_t)n];
            Solucao s;
            Status st = ERRO_MEMORIA;

            solucao_zerar(&s);
            printf("  lambda = ");
            imprimir_numero(lambdas[k]);
            printf(":  (A - lambda I) v = 0,  A - lambda I =\n");
            matriz_imprimir(B, -1);
            if (B != NULL)
                st = sistema_resolver(B, zeros, &s);
            if (st == OK)
                solucao_imprimir(&s);
            else
                printf("  erro: %s\n", status_texto(st));
            printf("  Livro:     autovetor ");
            imprimir_vetor(v_livro, n);
            printf("\n");
            registrar(st == OK && conferir(&s, SPI, 1, NULL, v_livro));
            solucao_liberar(&s);
            matriz_liberar(&B);
        }
    }
    matriz_liberar(&A);
    matriz_liberar(&I);
    free(zeros);
}

void exemplos_livro_executar(void)
{
    for (size_t i = 0; i < sizeof CASOS / sizeof CASOS[0]; i++)
        executar_caso(&CASOS[i]);

    caso_inversa("Exemplo 6.1 (p. 60-61)",
                 "M_B^C: B = {(1,0,1),(1,1,1),(1,1,2)}, C canonica; tres lados direitos",
                 3, A_6_1, INV_6_1);
    caso_inversa("Ex. Resolvido 7.12 (p. 76-78)",
                 "M_C^B = (M_B^C)^(-1), com M_B^C = (1 0 3; 1 2 0; -1 3 1)",
                 3, A_7_12, INV_7_12);
    caso_autovetores("Ex. Resolvido 9.7 (p. 120-121)",
                     "autovetores de T(x,y) = (y, 4x); A - lambda I por fusao de listas",
                     2, A_9_7, 2, L_9_7, V_9_7);
    caso_autovetores("Ex. Resolvidos 10.12 e 10.13 (p. 139-141)",
                     "autovetores de T(x,y,z) = (x+z, y+z, x+y+2z)",
                     3, A_10_13, 3, L_10_13, V_10_13);
}
