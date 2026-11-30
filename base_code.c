#include <stdio.h>
#include <stdlib.h>

typedef struct Node {
    int coluna;
    double valor;
    struct Node* prox;
} Node;

typedef struct {
    int num_linhas;
    int num_colunas;
    Node** linhas;
} Matriz;

Matriz* criar_matriz(int linhas, int colunas) {
    Matriz* m = (Matriz*)malloc(sizeof(Matriz));
    m->num_linhas = linhas;
    m->num_colunas = colunas;
    m->linhas = (Node**)malloc(linhas * sizeof(Node*));

    for (int i = 0; i < linhas; i++) {
        Node* head = NULL;
        for (int j = colunas -1; j >= 0; j--) {
            Node* novo = (Node*)malloc(sizeof(Node));
            novo->coluna = j;
            novo->valor = 0.0;
            novo->prox = head;
            head = novo;
        }
        m->linhas[i] = head;
    }
    return m;
}

void definir_valor(Matriz* m, int linha, int col, double valor) {
    Node* atual = m->linhas[linha];
    while (atual != NULL) {
        if (atual->coluna == col) {
            atual->valor = valor;
            return;
        }
        atual = atual->prox;
    }
}

double obter_valor(Matriz* m, int linha, int col) {
    Node* atual = m->linhas[linha];
    while (atual != NULL) {
        if (atual->coluna == col) {
            return atual->valor;
        }
        atual = atual->prox;
    }
    return 0.0;
}

void imprimir_matriz(Matriz* m) {
    for (int i = 0; i < m->num_linhas; i++) {
        Node* atual = m->linhas[i];
        while (atual != NULL) {
            if (atual->coluna == m->num_colunas -1) {
                printf("| ");
            }
            printf("%6.2f ", atual->valor);
            atual = atual->prox;
        }
        printf("\n");
    }
    printf("\n");
}

void eliminacao_gauss(Matriz* m) {
    int n = m->num_linhas;

    for (int k = 0; k < n -1; k++) {
        double pivo = obter_valor(m, k, k);

        for (int i = k + 1; i < n; i++) {
            double fator = obter_valor(m, i, k) / pivo;

            Node* no_pivo = m->linhas[k];
            Node* no_alvo = m->linhas[i];

            while (no_pivo != NULL && no_alvo != NULL) {
                if (no_alvo->coluna >= k) {
                    no_alvo->valor -= fator * no_pivo->valor;
                }
                no_pivo = no_pivo->prox;
                no_alvo = no_alvo->prox;
            }
        }
    }
}

void substituicao_reversa(Matriz* m, double* x) {
    int n = m->num_linhas;

    for (int i = n -1; i >= 0; i--) {
        double soma = obter_valor(m, i, n);
        double diag = 0.0;

        Node* atual = m->linhas[i];
        while (atual != NULL) {
            if (atual->coluna == i) {
                diag = atual->valor;
            } else if (atual->coluna > i && atual->coluna < n) {
                soma -= atual->valor * x[atual->coluna];
            }
            atual = atual->prox;
        }
        x[i] = soma / diag;
    }
}

void liberar_matriz(Matriz* m) {
    for (int i = 0; i < m->num_linhas; i++) {
        Node* atual = m->linhas[i];
        while (atual != NULL) {
            Node* temp = atual;
            atual = atual->prox;
            free(temp);
        }
    }
    free(m->linhas);
    free(m);
}

int main() {
    int n = 3;

    Matriz* m = criar_matriz(n, n + 1);

    double dados[3][4] = {
        { 2,  1, -1,  1},
        {-3, -1,  2,  1},
        {-2,  1,  2,  6}
    };

    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n + 1; j++) {
            definir_valor(m, i, j, dados[i][j]);
        }
    }

    printf("Matriz Aumentada Inicial (A | B):\n");
    imprimir_matriz(m);

    eliminacao_gauss(m);

    printf("Matriz Escalonada:\n");
    imprimir_matriz(m);

    double x[3];
    substituicao_reversa(m, x);

    printf("Solucao encontrada:\n");
    for (int i = 0; i < n; i++) {
        printf("x[%d] = %.2f\n", i, x[i]);
    }

    liberar_matriz(m);
    return 0;
}

