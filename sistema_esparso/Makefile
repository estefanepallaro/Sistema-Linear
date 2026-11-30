# Makefile -- sistema_esparso
#
#   make         compila
#   make run     compila e executa
#   make asan    compila com AddressSanitizer + UBSan (binario separado) e executa
#   make clean   apaga o que foi gerado
#
# Nao use -ffast-math: ele quebra a soma compensada e os testes de NaN/Inf.

CC      ?= cc
CFLAGS  ?= -std=c99 -Wall -Wextra -pedantic -O2
DEPS    = -MMD -MP
LDLIBS  = -lm

ALVO    = sistema_esparso
FONTES  = main.c comum.c lista.c matriz_esparsa.c sistema_linear.c \
          impressao.c conferencia.c exemplos_livro.c testes.c
OBJETOS = $(FONTES:.c=.o)

.PHONY: all run asan clean

all: $(ALVO)

$(ALVO): $(OBJETOS)
	$(CC) $(CFLAGS) $(OBJETOS) -o $@ $(LDLIBS)

%.o: %.c
	$(CC) $(CFLAGS) $(DEPS) -c $< -o $@

run: $(ALVO)
	./$(ALVO)

asan:
	$(CC) -std=c99 -Wall -Wextra -pedantic -g -O1 -fno-omit-frame-pointer \
	    -fsanitize=address,undefined $(FONTES) -o $(ALVO)_asan $(LDLIBS)
	./$(ALVO)_asan

clean:
	rm -f $(ALVO) $(ALVO)_asan $(OBJETOS) $(OBJETOS:.o=.d)
	rm -rf $(ALVO)_asan.dSYM

# dependencias dos .h geradas pelo compilador (-MMD)
-include $(OBJETOS:.o=.d)
