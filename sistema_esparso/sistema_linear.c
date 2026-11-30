/*
 * sistema_linear.c -- Gauss-Jordan esparso com pivoteamento parcial,
 * classificacao SPD/SPI/SI e refinamento iterativo.
 *
 * Etapas de uma resolucao:
 *   [A|b] -> escalonar (fase 1) -> reduzir (fase 2) -> extrair_solucao
 */
#include "sistema_linear.h"

#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>

/* Numero maximo de passos de refinamento iterativo. */
#define MAX_REFINAMENTOS 2

void solucao_zerar(Solucao *s)
{
    s->tipo = SI;
    s->num_incognitas = 0;
    s->posto = 0;
    s->x = NULL;
    s->dim_nucleo = 0;
    s->colunas_livres = NULL;
    s->nucleo = NULL;
    s->residuo_relativo = 0.0;
    s->residuo_nucleo = 0.0;
    s->refinamentos = 0;
}

void solucao_liberar(Solucao *s)
{
    if (s == NULL)
        return;
    free(s->x);
    free(s->colunas_livres);
    free(s->nucleo);
    solucao_zerar(s);
}

/*
 * Fase 1 -- eliminacao de Gauss com PIVOTEAMENTO PARCIAL (forma escalonada).
 *
 * Invariante: ao comecar a coluna k, as linhas r..m-1 nao tem nenhum no em
 * colunas < k. Logo o PRIMEIRO no de cada uma delas diz, em O(1), se ela
 * tem algo na coluna k.
 *   - pivo = maior |valor| da coluna k nas linhas r..m-1 (deixa |fator| <= 1,
 *     o que impede o crescimento do erro de arredondamento);
 *   - se nem o maior passa da tolerancia, a coluna e de variavel livre e o
 *     que sobrou nela e ruido: os nos sao removidos;
 *   - a troca de linhas troca so dois ponteiros: O(1), nada e copiado.
 */
static Status escalonar(MatrizEsparsa *M, int n, double tol_pivo,
                        int *col_pivo, int *posto)
{
    int m = M->num_linhas;
    int r = 0;

    for (int k = 0; k < n && r < m; k++) {
        int p = -1;
        double maior = 0.0;

        for (int i = r; i < m; i++) {
            const No *cab = M->linhas[i];
            if (cab != NULL && cab->coluna == k && fabs(cab->valor) > maior) {
                maior = fabs(cab->valor);
                p = i;
            }
        }

        if (p < 0 || maior <= tol_pivo) {           /* coluna sem pivo */
            for (int i = r; i < m; i++)
                if (M->linhas[i] != NULL && M->linhas[i]->coluna == k)
                    no_remover(&M->linhas[i]);
            continue;
        }

        if (p != r) {                                /* troca em O(1) */
            No *tmp = M->linhas[p];
            M->linhas[p] = M->linhas[r];
            M->linhas[r] = tmp;
        }

        {
            const No *linha_pivo = M->linhas[r];
            double pivo = linha_pivo->valor;

            for (int i = r + 1; i < m; i++) {
                double fator;
                Status st;
                if (M->linhas[i] == NULL || M->linhas[i]->coluna != k)
                    continue;
                fator = -M->linhas[i]->valor / pivo;    /* |fator| <= 1 */
                /* O elemento da coluna k vira zero EXATO: removemos o no em
                 * vez de subtrair e guardar um 1e-17 qualquer. */
                no_remover(&M->linhas[i]);
                st = lista_somar_multiplo(&M->linhas[i], linha_pivo->prox, fator);
                if (st != OK)
                    return st;
            }
        }
        col_pivo[r] = k;
        r++;
    }
    *posto = r;
    return OK;
}

/*
 * Fase 2 -- Gauss-Jordan de baixo para cima (forma escalonada REDUZIDA).
 * Cada pivo vira 1 e sua coluna e zerada nas linhas de cima. Indo de baixo
 * para cima, a linha do pivo ja so contem: o pivo, colunas livres e o lado
 * direito; por isso quase nao surge preenchimento.
 */
static Status reduzir(MatrizEsparsa *M, const int *col_pivo, int posto)
{
    for (int r = posto - 1; r >= 0; r--) {
        No *linha = M->linhas[r];           /* primeiro no = pivo */
        double pivo = linha->valor;
        int c = col_pivo[r];

        linha->valor = 1.0;
        for (No **elo = &linha->prox; *elo != NULL;) {
            (*elo)->valor /= pivo;
            if (!isfinite((*elo)->valor))
                return ERRO_NUMERICO;
            if ((*elo)->valor == 0.0)       /* underflow: nao guardamos zeros */
                no_remover(elo);
            else
                elo = &(*elo)->prox;
        }

        for (int i = 0; i < r; i++) {
            No **elo = &M->linhas[i];
            double fator;
            Status st;
            while (*elo != NULL && (*elo)->coluna < c)
                elo = &(*elo)->prox;
            if (*elo == NULL || (*elo)->coluna != c)
                continue;
            fator = -(*elo)->valor;
            no_remover(elo);                         /* zero exato */
            st = lista_somar_multiplo(elo, linha->prox, fator);
            if (st != OK)
                return st;
        }
    }
    return OK;
}

/* Le a forma reduzida: solucao particular, consistencia e base do nucleo. */
static Status extrair_solucao(const MatrizEsparsa *M, int n, const int *col_pivo,
                              int posto, double norma_A, double norma_b, Solucao *s)
{
    int m = M->num_linhas;
    int dim = n - posto;
    double tol;
    int *indice;

    s->num_incognitas = n;
    s->posto = posto;
    s->x = vetor_zeros((size_t)n);
    if (s->x == NULL)
        return ERRO_MEMORIA;

    /* Linha de pivo r:  x[col_pivo[r]] + (colunas livres) = lado direito.
     * Com as variaveis livres valendo 0, x[col_pivo[r]] = lado direito. */
    for (int r = 0; r < posto; r++) {
        const No *p = M->linhas[r];
        while (p != NULL && p->coluna < n)
            p = p->prox;
        if (p != NULL)
            s->x[col_pivo[r]] = p->valor;
    }
    for (int j = 0; j < n; j++)
        if (!isfinite(s->x[j]))
            return ERRO_NUMERICO;

    /* As linhas r >= posto viraram "0 = c". O sistema so e impossivel se
     * algum c for maior do que o arredondamento consegue explicar, isto e,
     * se nenhum x tiver residuo pequeno relativo a ||A|| ||x|| + ||b||. */
    tol = TOL_RELATIVA * (double)(m > n ? m : n) *
          (norma_A * vetor_norma_inf(s->x, n) + norma_b);
    for (int r = posto; r < m; r++) {
        for (const No *p = M->linhas[r]; p != NULL; p = p->prox) {
            if (fabs(p->valor) > tol) {
                free(s->x);
                s->x = NULL;
                s->tipo = SI;
                return OK;
            }
        }
    }

    s->tipo = (dim == 0) ? SPD : SPI;
    if (dim == 0)
        return OK;

    /* Base do nucleo: um vetor por variavel livre f, com x_f = 1, as outras
     * livres = 0 e  x[col_pivo[r]] = -a_rf  (forma reduzida). */
    s->dim_nucleo = dim;
    if ((size_t)dim > SIZE_MAX / (size_t)n)
        return ERRO_MEMORIA;
    s->colunas_livres = alocar((size_t)dim, sizeof *s->colunas_livres);
    s->nucleo = vetor_zeros((size_t)dim * (size_t)n);
    indice = alocar((size_t)n, sizeof *indice);
    if (s->colunas_livres == NULL || s->nucleo == NULL || indice == NULL) {
        free(indice);
        return ERRO_MEMORIA;
    }

    for (int j = 0; j < n; j++)
        indice[j] = -1;
    for (int r = 0; r < posto; r++)
        indice[col_pivo[r]] = -2;                    /* coluna de pivo */
    for (int j = 0, k = 0; j < n; j++) {
        if (indice[j] == -1) {
            indice[j] = k;
            s->colunas_livres[k] = j;
            s->nucleo[(size_t)k * (size_t)n + (size_t)j] = 1.0;
            k++;
        }
    }
    for (int r = 0; r < posto; r++) {
        for (const No *p = M->linhas[r]->prox; p != NULL && p->coluna < n; p = p->prox) {
            int k = indice[p->coluna];
            if (k >= 0)
                s->nucleo[(size_t)k * (size_t)n + (size_t)col_pivo[r]] = -p->valor;
        }
    }
    free(indice);
    return OK;
}

/* Uma passada completa sobre uma copia [A|b]; A nao e alterada. */
static Status resolver_uma_vez(const MatrizEsparsa *A, const double *b, Solucao *s)
{
    int m = A->num_linhas, n = A->num_colunas;
    double norma_A = matriz_norma_inf(A);
    double norma_b = vetor_norma_inf(b, m);
    double tol_pivo = TOL_RELATIVA * (double)(m > n ? m : n) * norma_A;
    MatrizEsparsa *M = NULL;
    int *col_pivo = NULL;
    int posto = 0;
    Status st = ERRO_MEMORIA;

    solucao_zerar(s);
    if (!isfinite(norma_A) || !isfinite(norma_b))
        return ERRO_NUMERICO;

    M = matriz_aumentada(A, b);
    col_pivo = alocar((size_t)(m < n ? m : n), sizeof *col_pivo);
    if (M != NULL && col_pivo != NULL) {
        st = escalonar(M, n, tol_pivo, col_pivo, &posto);
        if (st == OK)
            st = reduzir(M, col_pivo, posto);
        if (st == OK)
            st = extrair_solucao(M, n, col_pivo, posto, norma_A, norma_b, s);
    }
    matriz_liberar(&M);
    free(col_pivo);
    if (st != OK)
        solucao_liberar(s);
    return st;
}

/*
 * Refinamento iterativo: com r = b - Ax calculado com soma compensada,
 * resolve A d = r e troca x por x + d, mas so se o residuo diminuir.
 */
Status sistema_resolver(const MatrizEsparsa *A, const double *b, Solucao *s)
{
    int m, n;
    double norma_A, norma_b, res, escala;
    double *r = NULL, *r_novo = NULL, *x_novo = NULL;
    Status st;

    if (s == NULL)
        return ERRO_ARGUMENTO;
    solucao_zerar(s);
    if (A == NULL || b == NULL || A->num_colunas == INT_MAX)
        return ERRO_ARGUMENTO;
    m = A->num_linhas;
    n = A->num_colunas;
    for (int i = 0; i < m; i++)
        if (!isfinite(b[i]))
            return ERRO_ARGUMENTO;

    st = resolver_uma_vez(A, b, s);
    if (st != OK || s->tipo == SI)
        return st;

    norma_A = matriz_norma_inf(A);
    norma_b = vetor_norma_inf(b, m);
    r = vetor_zeros((size_t)m);
    r_novo = vetor_zeros((size_t)m);
    x_novo = vetor_zeros((size_t)n);
    if (r == NULL || r_novo == NULL || x_novo == NULL) {
        st = ERRO_MEMORIA;
    } else {
        res = matriz_residuo(A, b, s->x, r);
        for (int it = 0; it < MAX_REFINAMENTOS && res > 0.0 && st == OK; it++) {
            Solucao corr;
            int aceito = 0;
            st = resolver_uma_vez(A, r, &corr);
            if (st == OK && corr.tipo != SI) {
                double res_novo;
                for (int j = 0; j < n; j++)
                    x_novo[j] = s->x[j] + corr.x[j];
                res_novo = matriz_residuo(A, b, x_novo, r_novo);
                if (res_novo < res) {
                    double *tmp = s->x; s->x = x_novo; x_novo = tmp;
                    tmp = r; r = r_novo; r_novo = tmp;
                    res = res_novo;
                    s->refinamentos++;
                    aceito = 1;
                }
            }
            solucao_liberar(&corr);
            if (!aceito)
                break;
        }

        if (st == OK) {
            escala = norma_A * vetor_norma_inf(s->x, n) + norma_b;
            s->residuo_relativo = escala > 0.0 ? res / escala : 0.0;

            for (int k = 0; k < s->dim_nucleo; k++) {
                const double *v = &s->nucleo[(size_t)k * (size_t)n];
                double av = matriz_residuo(A, NULL, v, r);
                double den = norma_A * vetor_norma_inf(v, n);
                double q = den > 0.0 ? av / den : 0.0;
                if (q > s->residuo_nucleo)
                    s->residuo_nucleo = q;
            }
        }
    }
    free(r);
    free(r_novo);
    free(x_novo);
    if (st != OK)
        solucao_liberar(s);
    return st;
}

/* Como o vetor k da base vale 1 na k-esima variavel livre e 0 nas outras
 * livres, o coeficiente dele e simplesmente a coordenada livre de (v - base). */
int solucao_nucleo_contem(const Solucao *s, const double *v,
                          const double *base, double tol)
{
    int n = s->num_incognitas;
    double escala = 1.0;

    for (int j = 0; j < n; j++) {
        double a = v != NULL ? fabs(v[j]) : 0.0;
        double c = base != NULL ? fabs(base[j]) : 0.0;
        if (a > escala) escala = a;
        if (c > escala) escala = c;
    }
    for (int j = 0; j < n; j++) {
        double w = (v != NULL ? v[j] : 0.0) - (base != NULL ? base[j] : 0.0);
        for (int k = 0; k < s->dim_nucleo; k++) {
            int f = s->colunas_livres[k];
            double coef = (v != NULL ? v[f] : 0.0) - (base != NULL ? base[f] : 0.0);
            w -= coef * s->nucleo[(size_t)k * (size_t)n + (size_t)j];
        }
        if (fabs(w) > tol * escala)
            return 0;
    }
    return 1;
}
