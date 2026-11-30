/*
 * matriz_esparsa.c
 * ---------------------------------------------------------------------------
 * Versao revisada do base_code.c: resolve sistemas lineares  A x = b  com a
 * matriz A guardada como MATRIZ ESPARSA (uma lista encadeada por linha, so
 * com os elementos nao nulos, em ordem crescente de coluna).
 *
 * O que mudou em relacao ao base_code.c
 *   1. Matriz esparsa de verdade: criar a matriz nao aloca nenhum no; so os
 *      valores != 0 ocupam memoria. O base_code alocava m*(n+1) nos com 0.0,
 *      ou seja, era uma matriz DENSA guardada em listas.
 *   2. Fusao de listas: a operacao de linha  L_i <- L_i + f*L_k  percorre as
 *      duas listas ordenadas uma unica vez (como o "merge" do merge sort),
 *      criando nos novos (preenchimento) e removendo os que se cancelam.
 *      O base_code andava nas duas listas "em paralelo", o que so funciona
 *      quando todas as linhas tem exatamente as mesmas colunas.
 *   3. Estabilidade numerica:
 *        - pivoteamento parcial (a troca de linhas custa O(1): trocam-se so
 *          os ponteiros das listas);
 *        - tolerancias RELATIVAS a escala dos dados, nunca "valor == 0.0";
 *        - o sistema e classificado em SPD, SPI (com base do nucleo) ou SI,
 *          inclusive sistemas retangulares (m != n);
 *        - residuo b - Ax calculado com soma compensada (fma) e
 *          refinamento iterativo.
 *   4. Seguranca de memoria: todo malloc e verificado, os indices sao
 *      validados, nao ha vazamento em nenhum caminho de erro, as funcoes de
 *      liberacao aceitam NULL e anulam o ponteiro de quem chamou.
 *
 * Exemplos: sistemas A x = b resolvidos no livro "Algebra Linear" de
 * Sergio Luis Zani (ICMC-USP). Cada resultado e conferido com o do livro.
 *
 * Compilar:
 *   cc -std=c99 -Wall -Wextra -pedantic -O2 matriz_esparsa.c -o matriz_esparsa -lm
 * Conferir a memoria:
 *   macOS : leaks --atExit -- ./matriz_esparsa
 *   Linux : valgrind --leak-check=full ./matriz_esparsa
 *   ambos : compile com  -g -fsanitize=address,undefined
 * Nao use -ffast-math: ele quebra a soma compensada e os testes de NaN/Inf.
 */

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* ========================================================================= */
/* Parametros numericos                                                      */
/* ========================================================================= */

/* Tolerancia relativa basica: 16 unidades de arredondamento do double.
 * Toda decisao "isto e zero?" e feita RELATIVA a escala dos dados. */
#define TOL_RELATIVA     (16.0 * DBL_EPSILON)

/* Tolerancia para comparar o resultado calculado com a resposta do livro. */
#define TOL_CONFERENCIA  1e-9

/* Numero maximo de passos de refinamento iterativo. */
#define MAX_REFINAMENTOS 2

/* ========================================================================= */
/* Tipos                                                                     */
/* ========================================================================= */

/* Um no guarda UM elemento NAO NULO de uma linha. */
typedef struct No {
    int coluna;
    double valor;
    struct No *prox;
} No;

/* linhas[i] aponta para a lista da linha i: colunas em ordem estritamente
 * crescente e nenhum valor 0.0. Lista vazia (NULL) = linha toda nula. */
typedef struct {
    int num_linhas;
    int num_colunas;
    No **linhas;
} MatrizEsparsa;

typedef enum {
    OK = 0,
    ERRO_MEMORIA,    /* malloc falhou                                          */
    ERRO_ARGUMENTO,  /* ponteiro nulo, indice fora da matriz, NaN/Inf na entrada */
    ERRO_NUMERICO    /* NaN/Inf apareceu durante as contas (escala extrema)    */
} Status;

/* Classificacao do sistema, com a nomenclatura usual. */
typedef enum {
    SPD,  /* possivel e determinado:   uma unica solucao  */
    SPI,  /* possivel e indeterminado: infinitas solucoes */
    SI    /* impossivel:               nenhuma solucao    */
} TipoSistema;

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

/* Solucao geral (SPD ou SPI):  x = xp + t1*v1 + ... + td*vd,  ti reais. */

static const char *status_texto(Status s)
{
    switch (s) {
    case OK:             return "ok";
    case ERRO_MEMORIA:   return "memoria insuficiente";
    case ERRO_ARGUMENTO: return "argumento invalido";
    case ERRO_NUMERICO:  return "NaN/Inf durante o calculo";
    }
    return "status desconhecido";
}

/* ========================================================================= */
/* Alocacao segura                                                           */
/* ========================================================================= */

/* malloc de 'qtd' elementos de 'tam' bytes; recusa qtd*tam que estoure size_t. */
static void *alocar(size_t qtd, size_t tam)
{
    if (qtd == 0 || tam == 0 || qtd > SIZE_MAX / tam)
        return NULL;
    return malloc(qtd * tam);
}

/* Vetor de 'qtd' doubles, todos 0.0 (NULL se faltar memoria ou qtd == 0). */
static double *vetor_zeros(size_t qtd)
{
    double *v = alocar(qtd, sizeof *v);
    if (v != NULL)
        for (size_t i = 0; i < qtd; i++)
            v[i] = 0.0;
    return v;
}

static double vetor_norma_inf(const double *v, int n)
{
    double maior = 0.0;
    for (int i = 0; i < n; i++)
        if (fabs(v[i]) > maior)
            maior = fabs(v[i]);
    return maior;
}

/* ========================================================================= */
/* Listas (uma linha da matriz)                                              */
/* ========================================================================= */

static No *no_criar(int coluna, double valor, No *prox)
{
    No *novo = malloc(sizeof *novo);
    if (novo != NULL) {
        novo->coluna = coluna;
        novo->valor = valor;
        novo->prox = prox;
    }
    return novo;
}

static void lista_liberar(No *p)
{
    while (p != NULL) {
        No *prox = p->prox;
        free(p);
        p = prox;
    }
}

/* Remove o no apontado pelo elo *elo; depois disso *elo aponta para o seguinte. */
static void no_remover(No **elo)
{
    No *morto = *elo;
    *elo = morto->prox;
    free(morto);
}

/* Copia a lista 'origem' em *destino. Devolve o endereco do ultimo elo
 * (onde se pode pendurar mais um no) ou NULL se faltou memoria; nesse caso
 * a copia parcial ja foi liberada e *destino == NULL. */
static No **lista_copiar(const No *origem, No **destino)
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
 * FUSAO DE LISTAS:  destino <- destino + fator * fonte
 *
 * As duas listas estao ordenadas por coluna, entao basta percorre-las juntas
 * uma unica vez: O(|destino| + |fonte|).
 *   - coluna so no destino -> o no fica como esta;
 *   - coluna nas duas      -> soma; se o resultado e so ruido de
 *                             arredondamento (cancelamento), o no e REMOVIDO;
 *   - coluna so na fonte   -> cria um no novo (preenchimento, "fill-in").
 *
 * 'destino' e o endereco de um elo (a cabeca da linha ou o campo prox de um
 * no), entao a fusao pode comecar no meio de uma lista.
 * Pre-condicao: fonte e destino sao listas diferentes.
 * Se faltar memoria, a lista continua bem formada (encadeada e ordenada),
 * mas a conta fica incompleta: quem chamou deve descartar a matriz.
 */
static Status linha_somar_multiplo(No **destino, const No *fonte, double fator)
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

/* ========================================================================= */
/* Matriz esparsa                                                            */
/* ========================================================================= */

/* Matriz nula m x n: nenhuma linha tem nos. Memoria O(m), nao O(m*n). */
static MatrizEsparsa *matriz_criar(int num_linhas, int num_colunas)
{
    MatrizEsparsa *m;

    if (num_linhas <= 0 || num_colunas <= 0)
        return NULL;
    m = malloc(sizeof *m);
    if (m == NULL)
        return NULL;
    m->linhas = alocar((size_t)num_linhas, sizeof *m->linhas);
    if (m->linhas == NULL) {
        free(m);
        return NULL;
    }
    for (int i = 0; i < num_linhas; i++)
        m->linhas[i] = NULL;
    m->num_linhas = num_linhas;
    m->num_colunas = num_colunas;
    return m;
}

/* Libera tudo e anula o ponteiro do chamador (evita ponteiro pendurado). */
static void matriz_liberar(MatrizEsparsa **pm)
{
    MatrizEsparsa *m;

    if (pm == NULL || *pm == NULL)
        return;
    m = *pm;
    for (int i = 0; i < m->num_linhas; i++)
        lista_liberar(m->linhas[i]);
    free(m->linhas);
    free(m);
    *pm = NULL;
}

static int indice_valido(const MatrizEsparsa *m, int i, int j)
{
    return m != NULL && i >= 0 && i < m->num_linhas && j >= 0 && j < m->num_colunas;
}

/* a_ij <- valor. Insere, atualiza ou (se valor == 0) remove o no. */
static Status matriz_definir(MatrizEsparsa *m, int i, int j, double valor)
{
    No **elo;

    if (!indice_valido(m, i, j) || !isfinite(valor))
        return ERRO_ARGUMENTO;

    elo = &m->linhas[i];
    while (*elo != NULL && (*elo)->coluna < j)
        elo = &(*elo)->prox;

    if (*elo != NULL && (*elo)->coluna == j) {
        if (valor == 0.0)
            no_remover(elo);
        else
            (*elo)->valor = valor;
        return OK;
    }
    if (valor == 0.0)
        return OK;                       /* zero nao ocupa memoria */
    {
        No *novo = no_criar(j, valor, *elo);
        if (novo == NULL)
            return ERRO_MEMORIA;
        *elo = novo;
    }
    return OK;
}

static Status matriz_obter(const MatrizEsparsa *m, int i, int j, double *valor)
{
    const No *p;

    if (!indice_valido(m, i, j) || valor == NULL)
        return ERRO_ARGUMENTO;
    p = m->linhas[i];
    while (p != NULL && p->coluna < j)
        p = p->prox;
    *valor = (p != NULL && p->coluna == j) ? p->valor : 0.0;
    return OK;
}

/* Numero de elementos nao nulos armazenados. */
static size_t matriz_nnz(const MatrizEsparsa *m)
{
    size_t total = 0;
    if (m == NULL)
        return 0;
    for (int i = 0; i < m->num_linhas; i++)
        for (const No *p = m->linhas[i]; p != NULL; p = p->prox)
            total++;
    return total;
}

/* Monta a matriz esparsa a partir de um vetor denso m x n (por linhas),
 * guardando so os nao nulos. NULL se faltar memoria ou houver NaN/Inf. */
static MatrizEsparsa *matriz_de_densa(int m, int n, const double *a)
{
    MatrizEsparsa *M;

    if (a == NULL)
        return NULL;
    M = matriz_criar(m, n);
    if (M == NULL)
        return NULL;
    for (int i = 0; i < m; i++) {
        No **fim = &M->linhas[i];
        for (int j = 0; j < n; j++) {
            double v = a[(size_t)i * (size_t)n + (size_t)j];
            if (!isfinite(v)) {
                matriz_liberar(&M);
                return NULL;
            }
            if (v == 0.0)
                continue;
            *fim = no_criar(j, v, NULL);
            if (*fim == NULL) {
                matriz_liberar(&M);
                return NULL;
            }
            fim = &(*fim)->prox;
        }
    }
    return M;
}

static MatrizEsparsa *matriz_identidade(int n)
{
    MatrizEsparsa *I = matriz_criar(n, n);
    if (I == NULL)
        return NULL;
    for (int i = 0; i < n; i++) {
        I->linhas[i] = no_criar(i, 1.0, NULL);
        if (I->linhas[i] == NULL) {
            matriz_liberar(&I);
            return NULL;
        }
    }
    return I;
}

/* C = A + lambda*B, linha a linha, por FUSAO DE LISTAS.
 * NULL se as dimensoes nao batem, faltar memoria ou houver estouro. */
static MatrizEsparsa *matriz_combinar(const MatrizEsparsa *A, double lambda,
                                      const MatrizEsparsa *B)
{
    MatrizEsparsa *C;

    if (A == NULL || B == NULL || !isfinite(lambda) ||
        A->num_linhas != B->num_linhas || A->num_colunas != B->num_colunas)
        return NULL;
    C = matriz_criar(A->num_linhas, A->num_colunas);
    if (C == NULL)
        return NULL;
    for (int i = 0; i < A->num_linhas; i++) {
        if (lista_copiar(A->linhas[i], &C->linhas[i]) == NULL ||
            linha_somar_multiplo(&C->linhas[i], B->linhas[i], lambda) != OK) {
            matriz_liberar(&C);
            return NULL;
        }
    }
    return C;
}

/* ||A||_inf = maior soma de |a_ij| numa linha. */
static double matriz_norma_inf(const MatrizEsparsa *m)
{
    double maior = 0.0;
    for (int i = 0; i < m->num_linhas; i++) {
        double soma = 0.0;
        for (const No *p = m->linhas[i]; p != NULL; p = p->prox)
            soma += fabs(p->valor);
        if (soma > maior)
            maior = soma;
    }
    return maior;
}

/* Imprime em forma densa; '.' marca um zero que NAO esta armazenado.
 * Se coluna_barra >= 0, imprime '|' antes dessa coluna (matriz aumentada). */
static void matriz_imprimir(const MatrizEsparsa *m, int coluna_barra)
{
    if (m == NULL) {
        printf("    (matriz nula)\n");
        return;
    }
    for (int i = 0; i < m->num_linhas; i++) {
        const No *p = m->linhas[i];
        printf("  ");
        for (int j = 0; j < m->num_colunas; j++) {
            if (j == coluna_barra)
                printf("  |");
            if (p != NULL && p->coluna == j) {
                printf(" %8.4g", p->valor);
                p = p->prox;
            } else {
                printf(" %8s", ".");
            }
        }
        printf("\n");
    }
}

/* ========================================================================= */
/* Residuo com soma compensada                                               */
/* ========================================================================= */

/*
 * Devolve  bi - soma_j a_ij * x_j  com o algoritmo "Dot2" (Ogita, Rump e
 * Oishi, 2005): o erro de cada produto e obtido EXATAMENTE com fma e o de
 * cada soma com o TwoSum de Knuth; esses erros sao acumulados a parte e
 * somados no fim. O resultado e tao bom quanto se fosse calculado com o
 * dobro da precisao do double -- e isso que torna o refinamento util.
 */
static double residuo_linha(const No *linha, const double *x, double bi)
{
    double s = bi, erro = 0.0;
    for (; linha != NULL; linha = linha->prox) {
        double a = -linha->valor;
        double xj = x[linha->coluna];
        double p = a * xj;
        double ep = fma(a, xj, -p);            /* a*xj == p + ep, exato   */
        double t = s + p;
        double z = t - s;
        double es = (s - (t - z)) + (p - z);   /* s + p == t + es, exato  */
        s = t;
        erro += ep + es;
    }
    return s + erro;
}

/* r = b - A x (b == NULL vale como vetor nulo). Devolve ||r||_inf. */
static double calcular_residuo(const MatrizEsparsa *A, const double *b,
                               const double *x, double *r)
{
    double maior = 0.0;
    for (int i = 0; i < A->num_linhas; i++) {
        r[i] = residuo_linha(A->linhas[i], x, b != NULL ? b[i] : 0.0);
        if (fabs(r[i]) > maior)
            maior = fabs(r[i]);
    }
    return maior;
}

/* y = A x */
static void matriz_vezes_vetor(const MatrizEsparsa *A, const double *x, double *y)
{
    for (int i = 0; i < A->num_linhas; i++)
        y[i] = -residuo_linha(A->linhas[i], x, 0.0);
}

/* ========================================================================= */
/* Resolucao de A x = b                                                      */
/* ========================================================================= */

static void solucao_zerar(Solucao *s)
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

/* Pode ser chamada sempre, inclusive depois de um erro e mais de uma vez. */
static void solucao_liberar(Solucao *s)
{
    if (s == NULL)
        return;
    free(s->x);
    free(s->colunas_livres);
    free(s->nucleo);
    solucao_zerar(s);
}

/* [A | b]: copia de A com b pendurado no fim de cada linha (coluna n). */
static MatrizEsparsa *montar_aumentada(const MatrizEsparsa *A, const double *b)
{
    int n = A->num_colunas;
    MatrizEsparsa *M;

    if (n == INT_MAX)
        return NULL;
    M = matriz_criar(A->num_linhas, n + 1);
    if (M == NULL)
        return NULL;
    for (int i = 0; i < A->num_linhas; i++) {
        No **fim = lista_copiar(A->linhas[i], &M->linhas[i]);
        if (fim == NULL) {
            matriz_liberar(&M);
            return NULL;
        }
        if (b[i] != 0.0) {
            *fim = no_criar(n, b[i], NULL);
            if (*fim == NULL) {
                matriz_liberar(&M);
                return NULL;
            }
        }
    }
    return M;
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
                st = linha_somar_multiplo(&M->linhas[i], linha_pivo->prox, fator);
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
            st = linha_somar_multiplo(elo, linha->prox, fator);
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

/* Uma passada completa: [A|b] -> escalonada -> reduzida -> solucao.
 * A nao e alterada (o trabalho e feito numa copia). */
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

    M = montar_aumentada(A, b);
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
 * Resolve A x = b (A m x n, qualquer formato) e classifica o sistema.
 * 's' nao precisa estar inicializada; depois da chamada, chame SEMPRE
 * solucao_liberar(s), mesmo que o retorno seja um erro.
 *
 * Refinamento iterativo: com r = b - Ax calculado com soma compensada,
 * resolve A d = r e troca x por x + d, mas so se o residuo diminuir.
 */
static Status sistema_resolver(const MatrizEsparsa *A, const double *b, Solucao *s)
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
        res = calcular_residuo(A, b, s->x, r);
        for (int it = 0; it < MAX_REFINAMENTOS && res > 0.0 && st == OK; it++) {
            Solucao corr;
            int aceito = 0;
            st = resolver_uma_vez(A, r, &corr);
            if (st == OK && corr.tipo != SI) {
                double res_novo;
                for (int j = 0; j < n; j++)
                    x_novo[j] = s->x[j] + corr.x[j];
                res_novo = calcular_residuo(A, b, x_novo, r_novo);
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
                double av = calcular_residuo(A, NULL, v, r);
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

/* ========================================================================= */
/* Impressao e conferencia com o livro                                       */
/* ========================================================================= */

/* Imprime como fracao p/q (q <= 100) quando o valor e uma, senao em %g. */
static void imprimir_numero(double v)
{
    if (fabs(v) < 1e9) {
        for (int q = 1; q <= 100; q++) {
            double p = round(v * q);
            if (fabs(v - p / q) <= 1e-10 * (fabs(v) > 1.0 ? fabs(v) : 1.0)) {
                if (p == 0.0)
                    p = 0.0;                      /* evita imprimir "-0" */
                if (q == 1)
                    printf("%.0f", p);
                else
                    printf("%.0f/%d", p, q);
                return;
            }
        }
    }
    printf("%.10g", v);
}

/* v == NULL imprime o vetor nulo. */
static void imprimir_vetor(const double *v, int n)
{
    printf("(");
    for (int j = 0; j < n; j++) {
        if (j > 0)
            printf(", ");
        imprimir_numero(v != NULL ? v[j] : 0.0);
    }
    printf(")");
}

static void solucao_imprimir(const Solucao *s)
{
    int n = s->num_incognitas;

    if (s->tipo == SI) {
        printf("  Resultado: SI -- sistema impossivel (posto de A = %d)\n", s->posto);
        return;
    }
    if (s->tipo == SPD) {
        printf("  Resultado: SPD (posto %d)  x = ", s->posto);
        imprimir_vetor(s->x, n);
        printf("\n");
    } else {
        printf("  Resultado: SPI (posto %d), variavel(is) livre(s):", s->posto);
        for (int k = 0; k < s->dim_nucleo; k++)
            printf(" x%d", s->colunas_livres[k] + 1);
        printf("\n             x = xp");
        for (int k = 0; k < s->dim_nucleo; k++)
            printf(" + t%d*v%d", k + 1, k + 1);
        printf("\n             xp = ");
        imprimir_vetor(s->x, n);
        for (int k = 0; k < s->dim_nucleo; k++) {
            printf("\n             v%d = ", k + 1);
            imprimir_vetor(&s->nucleo[(size_t)k * (size_t)n], n);
        }
        printf("\n");
    }
    printf("  residuo relativo = %.1e", s->residuo_relativo);
    if (s->dim_nucleo > 0)
        printf(";  ||Av||/(||A|| ||v||) = %.1e", s->residuo_nucleo);
    if (s->refinamentos > 0)
        printf(";  refinamentos aceitos: %d", s->refinamentos);
    printf("\n");
}

/* (v - base) pertence ao espaco gerado pela base do nucleo calculada?
 * Como o vetor k da base vale 1 na k-esima variavel livre e 0 nas outras
 * livres, o coeficiente dele e simplesmente a coordenada livre de (v - base).
 * NULL vale como vetor nulo. */
static int no_espaco_solucao(const Solucao *s, const double *v, const double *base)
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
        if (fabs(w) > TOL_CONFERENCIA * escala)
            return 0;
    }
    return 1;
}

/* Mesmo tipo, mesma dimensao do nucleo, a solucao do livro e solucao e
 * cada vetor do nucleo do livro esta no nucleo calculado. Com dimensoes
 * iguais isso garante que os dois conjuntos-solucao sao o mesmo. */
static int conferir(const Solucao *s, TipoSistema tipo, int dim,
                    const double *x_livro, const double *nucleo_livro)
{
    if (s->tipo != tipo)
        return 0;
    if (tipo == SI)
        return 1;
    if (s->dim_nucleo != dim || !no_espaco_solucao(s, x_livro, s->x))
        return 0;
    for (int k = 0; k < dim; k++)
        if (!no_espaco_solucao(s, &nucleo_livro[(size_t)k * (size_t)s->num_incognitas], NULL))
            return 0;
    return 1;
}

static int g_casos = 0;
static int g_conferem = 0;

static void registrar(int confere)
{
    g_casos++;
    if (confere)
        g_conferem++;
    printf("  >> %s\n", confere ? "CONFERE" : "*** NAO CONFERE ***");
}

static void cabecalho(const char *referencia, const char *descricao)
{
    printf("\n--------------------------------------------------------------------\n");
    printf("%s\n  %s\n", referencia, descricao);
}

static void imprimir_sistema(const MatrizEsparsa *A, const double *b)
{
    MatrizEsparsa *M = montar_aumentada(A, b);
    printf("  [A | b]: %dx%d, %zu nao nulos em A  ('.' = zero nao armazenado)\n",
           A->num_linhas, A->num_colunas, matriz_nnz(A));
    matriz_imprimir(M, A->num_colunas);
    matriz_liberar(&M);
}

/* ========================================================================= */
/* Exemplos do livro (Algebra Linear, S. L. Zani, ICMC-USP)                  */
/* ========================================================================= */

typedef struct {
    const char *referencia;
    const char *descricao;
    int m, n;
    const double *A;            /* m x n, por linhas                          */
    const double *b;            /* m valores; NULL = sistema homogeneo        */
    TipoSistema tipo;           /* resposta do livro                          */
    int dim_nucleo;
    const double *x;            /* solucao (SPD) ou uma solucao (SPI);
                                   NULL = vetor nulo                          */
    const double *nucleo;       /* dim_nucleo vetores que geram o nucleo      */
} CasoLivro;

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

/* Teste de estabilidade (nao e do livro): pivo minusculo. */
static const double A_PIVO[]  = { 1e-20, 1,   1, 1 };
static const double b_PIVO[]  = { 1, 2 };
static const double x_PIVO[]  = { 1, 1 };

static const CasoLivro CASOS[] = {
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
    { "Teste de estabilidade (nao e do livro)",
      "pivo minusculo: sem pivoteamento (base_code) sai x = (0, 1), errado",
      2, 2, A_PIVO, b_PIVO, SPD, 0, x_PIVO, NULL },
};

static void imprimir_resposta_livro(const CasoLivro *c)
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

static void executar_caso(const CasoLivro *c)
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
        imprimir_resposta_livro(c);
    } else {
        printf("  erro: %s\n", status_texto(st));
    }
    registrar(st == OK && conferir(&s, c->tipo, c->dim_nucleo, c->x, c->nucleo));
    solucao_liberar(&s);
    matriz_liberar(&A);
    free(zeros);
}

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

/* ========================================================================= */
/* Demonstracoes e testes que nao sao do livro                               */
/* ========================================================================= */

static void caso_fusao(void)
{
    static const double a[]   = { 1, 0, 2,   0, 3, 0 };
    static const double b[]   = { 0, 1, -2,  4, 0, 0 };
    static const double esp[] = { 1, 1, 0,   4, 3, 0 };
    MatrizEsparsa *A = matriz_de_densa(2, 3, a);
    MatrizEsparsa *B = matriz_de_densa(2, 3, b);
    MatrizEsparsa *C = matriz_combinar(A, 1.0, B);
    MatrizEsparsa *Z = matriz_combinar(A, -1.0, A);
    int ok = (A != NULL && B != NULL && C != NULL && Z != NULL);

    cabecalho("Fusao de listas (nao e do livro)",
              "C = A + B: coluna so de um lado e copiada, comum e somada, "
              "cancelamento some");
    if (ok) {
        printf("  A (%zu nos):\n", matriz_nnz(A));
        matriz_imprimir(A, -1);
        printf("  B (%zu nos):\n", matriz_nnz(B));
        matriz_imprimir(B, -1);
        printf("  C = A + B (%zu nos; 2 + (-2) na posicao (1,3) virou zero e o no saiu):\n",
               matriz_nnz(C));
        matriz_imprimir(C, -1);
        printf("  A - A tem %zu nos\n", matriz_nnz(Z));
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 3; j++) {
                double v;
                if (matriz_obter(C, i, j, &v) != OK || v != esp[i * 3 + j])
                    ok = 0;
            }
        ok = ok && matriz_nnz(C) == 4 && matriz_nnz(Z) == 0;
    }
    registrar(ok);
    matriz_liberar(&A);
    matriz_liberar(&B);
    matriz_liberar(&C);
    matriz_liberar(&Z);
}

/* Sistema tridiagonal grande: mostra a economia de memoria da matriz esparsa. */
static void caso_esparso_grande(int n)
{
    MatrizEsparsa *A = matriz_criar(n, n);
    double *x_exato = vetor_zeros((size_t)n);
    double *b = vetor_zeros((size_t)n);
    Solucao s;
    Status st = ERRO_MEMORIA;
    int ok = 0;

    solucao_zerar(&s);
    cabecalho("Matriz esparsa grande (nao e do livro)",
              "tridiagonal n x n: 2 na diagonal, -1 ao lado; b = A x_exato");
    if (A != NULL && x_exato != NULL && b != NULL) {
        st = OK;
        for (int i = 0; i < n && st == OK; i++) {
            st = matriz_definir(A, i, i, 2.0);
            if (st == OK && i > 0)
                st = matriz_definir(A, i, i - 1, -1.0);
            if (st == OK && i + 1 < n)
                st = matriz_definir(A, i, i + 1, -1.0);
            x_exato[i] = (double)((i * 7) % 11) - 5.0;   /* inteiros em [-5, 5] */
        }
    }
    if (st == OK) {
        size_t nnz = matriz_nnz(A);
        double densos = (double)n * (double)(n + 1);
        matriz_vezes_vetor(A, x_exato, b);
        printf("  n = %d: matriz esparsa com %zu nos (%.1f KB)\n", n, nnz,
               (double)nnz * sizeof(No) / 1024.0);
        printf("  o base_code alocaria n(n+1) = %.0f nos (%.1f MB)\n", densos,
               densos * sizeof(No) / (1024.0 * 1024.0));
        st = sistema_resolver(A, b, &s);
    }
    if (st == OK && s.tipo == SPD) {
        double erro = 0.0;
        for (int i = 0; i < n; i++)
            if (fabs(s.x[i] - x_exato[i]) > erro)
                erro = fabs(s.x[i] - x_exato[i]);
        erro /= vetor_norma_inf(x_exato, n);
        printf("  Resultado: SPD (posto %d); erro relativo max|x - x_exato|/max|x_exato| = %.1e\n",
               s.posto, erro);
        printf("  residuo relativo = %.1e;  refinamentos aceitos: %d\n",
               s.residuo_relativo, s.refinamentos);
        ok = erro < 1e-8;
    } else {
        printf("  erro: %s\n", st != OK ? status_texto(st) : "classificacao inesperada");
    }
    registrar(ok);
    solucao_liberar(&s);
    matriz_liberar(&A);
    free(x_exato);
    free(b);
}

static int checar(const char *descricao, int condicao)
{
    printf("  [%s] %s\n", condicao ? "ok" : "FALHOU", descricao);
    return condicao;
}

static void testes_robustez(void)
{
    MatrizEsparsa *A = matriz_criar(2, 2);
    MatrizEsparsa *nula = NULL;
    double b_nan[2] = { 1.0, NAN };
    double b_ok[2] = { 1.0, 1.0 };
    double v;
    Solucao s;
    int ok = 1;

    cabecalho("Seguranca de memoria e validacao (nao e do livro)",
              "entradas invalidas devem ser recusadas sem quebrar nem vazar");
    if (!checar("matriz_criar(2, 2)", A != NULL)) {
        registrar(0);
        return;
    }
    ok &= checar("matriz_criar(0, 3) e matriz_criar(3, -1) devolvem NULL",
                 matriz_criar(0, 3) == NULL && matriz_criar(3, -1) == NULL);
    matriz_liberar(&nula);
    matriz_liberar(NULL);
    ok &= checar("matriz_liberar aceita NULL", 1);
    ok &= checar("definir fora da matriz -> ERRO_ARGUMENTO",
                 matriz_definir(A, 2, 0, 1.0) == ERRO_ARGUMENTO &&
                 matriz_definir(A, 0, -1, 1.0) == ERRO_ARGUMENTO);
    ok &= checar("definir NaN ou Inf -> ERRO_ARGUMENTO",
                 matriz_definir(A, 0, 0, NAN) == ERRO_ARGUMENTO &&
                 matriz_definir(A, 0, 0, INFINITY) == ERRO_ARGUMENTO);
    ok &= checar("definir dois valores -> 2 nos",
                 matriz_definir(A, 0, 0, 5.0) == OK &&
                 matriz_definir(A, 1, 1, 7.0) == OK && matriz_nnz(A) == 2);
    ok &= checar("definir 0.0 remove o no (nao guarda zeros)",
                 matriz_definir(A, 0, 0, 0.0) == OK && matriz_nnz(A) == 1);
    ok &= checar("obter fora da matriz -> ERRO_ARGUMENTO",
                 matriz_obter(A, 5, 5, &v) == ERRO_ARGUMENTO);
    ok &= checar("resolver com NaN em b -> ERRO_ARGUMENTO",
                 sistema_resolver(A, b_nan, &s) == ERRO_ARGUMENTO);
    solucao_liberar(&s);
    ok &= checar("resolver com A == NULL -> ERRO_ARGUMENTO",
                 sistema_resolver(NULL, b_ok, &s) == ERRO_ARGUMENTO);
    solucao_liberar(&s);
    ok &= checar("resolver com solucao == NULL -> ERRO_ARGUMENTO",
                 sistema_resolver(A, b_ok, NULL) == ERRO_ARGUMENTO);
    ok &= checar("A = (0 0;0 7), b = (1,1): linha 0 = 1 -> SI",
                 sistema_resolver(A, b_ok, &s) == OK && s.tipo == SI && s.x == NULL);
    solucao_liberar(&s);
    solucao_liberar(&s);
    ok &= checar("solucao_liberar pode ser chamada duas vezes", 1);
    matriz_liberar(&A);
    ok &= checar("matriz_liberar anula o ponteiro do chamador", A == NULL);
    registrar(ok);
}

/* ========================================================================= */

int main(void)
{
    static const double A_6_1[]    = { 1, 1, 1,   0, 1, 1,   1, 1, 2 };
    static const double INV_6_1[]  = { 1, -1, 0,   1, 1, -1,   -1, 0, 1 };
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

    printf("Sistemas lineares Ax = b com matriz esparsa (listas encadeadas)\n");
    printf("Exemplos de 'Algebra Linear', Sergio L. Zani (ICMC-USP)\n");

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

    caso_fusao();
    caso_esparso_grande(2000);
    testes_robustez();

    printf("\n====================================================================\n");
    printf("Resumo: %d de %d casos conferem com a referencia.\n", g_conferem, g_casos);
    return g_conferem == g_casos ? EXIT_SUCCESS : EXIT_FAILURE;
}
