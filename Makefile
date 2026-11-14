# Nome dell'eseguibile finale dell'applicazione (quando scriverai il main in src)
TARGET_NAME = ga_program

# Directory del progetto
SRCDIR = src
INCDIR = include
OBJDIR = obj
BINDIR = bin
TESTDIR = tests

# Percorso finale dell'eseguibile finale dentro bin/
TARGET = $(BINDIR)/$(TARGET_NAME)

# Compilatore
CC = gcc

# Flag di compilazione e sanificazione di base
CFLAGS = -Wall -Wextra -g -O1 -I$(INCDIR) -fsanitize=address -fsanitize=undefined
LDFLAGS = -fsanitize=address -fsanitize=undefined -lm

# Individua automaticamente tutti i file .c nella cartella src/
SRCS = $(wildcard $(SRCDIR)/*.c)
# Genera i percorsi dei file .o dentro la cartella obj/
OBJS = $(patsubst $(SRCDIR)/%.c, $(OBJDIR)/%.o, $(SRCS))

# Individua automaticamente tutti i file .c nella cartella tests/
TEST_SRCS = $(wildcard $(TESTDIR)/*.c)
# Genera i percorsi dei binari di test dentro bin/
TEST_TARGETS = $(patsubst $(TESTDIR)/%.c, $(BINDIR)/%, $(TEST_SRCS))

.PHONY: all clean run test format coverage

all: $(TARGET)

# Compilazione ed esecuzione dei test unitari isolati
test: $(OBJS) $(TEST_TARGETS)
	@echo "--- Esecuzione di tutti i Test ---"
	@for test_exe in $(TEST_TARGETS); do \
		echo "Esecuzione di $$test_exe..."; \
		./$$test_exe || exit 1; \
	done
	@echo "-> Tutti i test sono passati con successo!"

# Regola per compilare i singoli file di test linkandoli con le funzioni del progetto
$(BINDIR)/%: $(TESTDIR)/%.c $(OBJS) | $(BINDIR)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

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

# Formattazione del codice con clang-format (Stile Google)
format:
	clang-format -style=google -i src/*.c include/*.h tests/*.c
	@echo "-> Codice formattato secondo le linee guida Google."

# Generazione del report di Code Coverage (Richiede lcov installato: sudo apt install lcov)
coverage:
	@echo "--- Pulizia e Ricompilazione per Code Coverage ---"
	@$(MAKE) clean
	@echo "--- Compilazione con flag di coverage (--coverage) ---"
	@$(MAKE) CFLAGS="$(CFLAGS) --coverage" LDFLAGS="$(LDFLAGS) --coverage" test
	@echo "--- Estrazione metriche e generazione report HTML ---"
	@mkdir -p coverage_report
	@lcov --capture --directory . --output-file coverage_report/coverage.info --rc lcov_branch_coverage=1 --quiet
	@lcov --remove coverage_report/coverage.info '/usr/*' 'tests/*' --output-file coverage_report/coverage.info --quiet
	@genhtml coverage_report/coverage.info --output-directory coverage_report/html --rc lcov_branch_coverage=1 --quiet
	@echo "-> Report di Code Coverage generato con successo!"
	@echo "-> Apri il file: coverage_report/html/index.html nel tuo browser."

# Pulizia completa
clean:
	rm -rf $(OBJDIR) $(BINDIR) $(TARGET_NAME) coverage_report *.gcno *.gcda *.info
	@echo "-> Pulizia completata."