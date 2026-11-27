# Nome dell'eseguibile finale dell'applicazione
TARGET_NAME = ga_program

# Directory del progetto
SRCDIR = src
INCDIR = include
OBJDIR = obj
BINDIR = bin
TESTDIR = tests
UNITYDIR = $(TESTDIR)/unity/src

EX_KNAPSACK_SRC = examples/knapsack/knapsack.c
EX_KNAPSACK_BIN = $(BINDIR)/examples/knapsack

EX_TSP_SRC = examples/tsp/tsp.c
EX_TSP_BIN = $(BINDIR)/examples/tsp

EX_HETEROGENEOUS_SRC = examples/heterogeneous/heterogeneous.c
EX_HETEROGENEOUS_BIN = $(BINDIR)/examples/heterogeneous

# Percorso finale dell'eseguibile dentro bin/
TARGET = $(BINDIR)/$(TARGET_NAME)

# Compilatore
CC = gcc

# Flag di compilazione e sanificazione di base (con supporto float/double per Unity)
CFLAGS = -Wall -Wextra -g -O1 -I$(INCDIR) -I$(UNITYDIR) -DUNITY_INCLUDE_FLOAT -DUNITY_INCLUDE_DOUBLE -fsanitize=address -fsanitize=undefined
LDFLAGS = -fsanitize=address -fsanitize=undefined -lm

# Individua automaticamente tutti i file .c nella cartella src/
SRCS = $(wildcard $(SRCDIR)/*.c)
# Genera i percorsi dei file .o dentro la cartella obj/
OBJS = $(patsubst $(SRCDIR)/%.c, $(OBJDIR)/%.o, $(SRCS))

# Oggetti specifici di Unity
UNITY_OBJ = $(OBJDIR)/unity.o

# Individua tutti i file di test (.c) in tests/ escludendo la cartella unity/
TEST_SRCS = $(filter-out $(UNITYDIR)/%, $(wildcard $(TESTDIR)/*.c $(TESTDIR)/**/*.c))
# Genera i percorsi dei binari di test dentro bin/
TEST_TARGETS = $(patsubst $(TESTDIR)/%.c, $(BINDIR)/%, $(TEST_SRCS))

.PHONY: all clean run test knapsack run-knapsack format coverage

all: $(TARGET)

# Compilazione ed esecuzione dei test unitari con Unity
test: $(OBJS) $(UNITY_OBJ) $(TEST_TARGETS)
	@echo "--- Esecuzione di tutti i Test con Unity ---"
	@for test_exe in $(TEST_TARGETS); do \
		echo "Esecuzione di $$test_exe..."; \
		./$$test_exe || exit 1; \
	done
	@echo "-> Tutti i test sono passati con successo!"

# Regola per compilare i singoli file di test linkandoli con gli oggetti del progetto e Unity
$(BINDIR)/%: $(TESTDIR)/%.c $(OBJS) $(UNITY_OBJ) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) $(UNITY_OBJ) -o $@ $(LDFLAGS)

# Compilazione del file sorgente di Unity in un oggetto (.o)
$(UNITY_OBJ): $(UNITYDIR)/unity.c | $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Link dell'eseguibile finale dell'applicazione
$(TARGET): $(OBJS) | $(BINDIR)
	@if nm $(OBJS) 2>/dev/null | grep -q " T main"; then \
		$(CC) $(OBJS) -o $(TARGET) $(LDFLAGS); \
		ln -sf $(TARGET) $(TARGET_NAME); \
		echo "-> Creato collegamento dell'eseguibile nella root: ./$(TARGET_NAME)"; \
	else \
		echo "-> Nota: Nessun 'main' globale trovato in '$(SRCDIR)/'. Eseguibile principale saltato."; \
	fi

# Compilazione dei file .c in .o standard
$(OBJDIR)/%.o: $(SRCDIR)/%.c | $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Regole di supporto per creare le cartelle se non esistono
$(OBJDIR):
	mkdir -p $(OBJDIR)

$(BINDIR):
	mkdir -p $(BINDIR)

# Esecuzione del programma standard
run: all
	@if [ -f ./$(TARGET_NAME) ]; then \
		echo "--- Esecuzione con Sanitizer attivi ---"; \
		./$(TARGET_NAME); \
	else \
		echo "Errore: Compila prima l'eseguibile con un main valido."; \
	fi

# Compilazione ed esecuzione dell'esempio Knapsack
$(EX_KNAPSACK_BIN): $(EX_KNAPSACK_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

knapsack: $(EX_KNAPSACK_BIN)

run-knapsack: knapsack
	@echo "--- Esecuzione esempio Knapsack ---"
	./$(EX_KNAPSACK_BIN)


# Compilazione ed esecuzione dell'esempio TSP
$(EX_TSP_BIN): $(EX_TSP_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

tsp: $(EX_TSP_BIN)

run-tsp: tsp
	@echo "--- Esecuzione esempio Knaptspsack ---"
	./$(EX_TSP_BIN)

# Compilazione ed esecuzione dell'esempio Heterogeneous
$(EX_HETEROGENEOUS_BIN): $(EX_HETEROGENEOUS_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

heterogeneous: $(EX_HETEROGENEOUS_BIN)

run-heterogeneous: heterogeneous
	@echo "--- Esecuzione esempio Heterogeneous ---"
	./$(EX_HETEROGENEOUS_BIN)

# Formattazione del codice con clang-format (Stile Google)
format:
	clang-format -style=google -i src/*.c include/*.h tests/*.c tests/*/*.c examples/knapsack/*.c
	@echo "-> Codice formattato secondo le linee guida Google."

# Generazione del report di Code Coverage (Richiede lcov installato: sudo apt install lcov)
coverage:
	@echo "--- Pulizia e Ricompilazione per Code Coverage ---"
	@$(MAKE) clean
	@echo "--- Compilazione con flag di coverage ---"
	@$(MAKE) CFLAGS="$(CFLAGS) --coverage" LDFLAGS="$(LDFLAGS) --coverage" test
	@echo "--- Estrazione metriche e generazione report HTML ---"
	@mkdir -p coverage_report
	@lcov --capture --directory . \
	      --output-file coverage_report/coverage.info \
	      --rc branch_coverage=1 --quiet
	@lcov --remove coverage_report/coverage.info '/usr/*' 'tests/*' \
	      --output-file coverage_report/coverage.info \
	      --rc branch_coverage=1 --quiet
	@genhtml coverage_report/coverage.info \
	         --output-directory coverage_report/html \
	         --branch-coverage --quiet
	@echo "-> Report di Code Coverage generato con successo!"
	@echo "-> Apri il file: coverage_report/html/index.html nel tuo browser."
	
# Pulizia completa
clean:
	rm -rf $(OBJDIR) $(BINDIR) $(TARGET_NAME) coverage_report *.gcno *.gcda *.info *.csv *.png examples/heterogeneous/*.csv examples/heterogeneous/*.png
	@echo "-> Pulizia completata."