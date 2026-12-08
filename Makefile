# Final executable name of the application
TARGET_NAME = ga_program

# Project directories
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

EX_GP_SRC = examples/genetic_programming/genetic_programming.c
EX_GP_BIN = $(BINDIR)/examples/genetic_programming

# Final executable path inside bin/
TARGET = $(BINDIR)/$(TARGET_NAME)

# Compiler
CC = gcc

# Base compile and sanitizer flags (with float/double support for Unity)
CFLAGS = -Wall -Wextra -g -O1 -I$(INCDIR) -I$(UNITYDIR) -DUNITY_INCLUDE_FLOAT -DUNITY_INCLUDE_DOUBLE -fsanitize=address -fsanitize=undefined
LDFLAGS = -fsanitize=address -fsanitize=undefined -lm

# Automatically find all .c files in src/
SRCS = $(wildcard $(SRCDIR)/*.c)
# Generate .o file paths inside obj/
OBJS = $(patsubst $(SRCDIR)/%.c, $(OBJDIR)/%.o, $(SRCS))

# Unity-specific object
UNITY_OBJ = $(OBJDIR)/unity.o

# Find all test files (.c) in tests/ excluding the unity/ directory
TEST_SRCS = $(filter-out $(UNITYDIR)/%, $(wildcard $(TESTDIR)/*.c $(TESTDIR)/**/*.c))
# Generate test binary paths inside bin/
TEST_TARGETS = $(patsubst $(TESTDIR)/%.c, $(BINDIR)/%, $(TEST_SRCS))

.PHONY: all clean run test knapsack run-knapsack tsp run-tsp heterogeneous run-heterogeneous gp run-gp format coverage


all: $(TARGET)

# Compile and run unit tests with Unity
test: $(OBJS) $(UNITY_OBJ) $(TEST_TARGETS)
	@echo "--- Running tests with Unity ---"
	@for test_exe in $(TEST_TARGETS); do \
		echo "Running $$test_exe..."; \
		./$$test_exe || exit 1; \
	done
	@echo "-> All tests passed successfully!"

# Rule to compile individual test files and link them with project objects and Unity
$(BINDIR)/%: $(TESTDIR)/%.c $(OBJS) $(UNITY_OBJ) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) $(UNITY_OBJ) -o $@ $(LDFLAGS)

# Compile the Unity source file into an object (.o)
$(UNITY_OBJ): $(UNITYDIR)/unity.c | $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Link the final application executable
$(TARGET): $(OBJS) | $(BINDIR)
	@if nm $(OBJS) 2>/dev/null | grep -q " T main"; then \
		$(CC) $(OBJS) -o $(TARGET) $(LDFLAGS); \
		ln -sf $(TARGET) $(TARGET_NAME); \
		echo "-> Created executable symlink at root: ./$(TARGET_NAME)"; \
	else \
		echo "-> Note: no 'main' found in '$(SRCDIR)/'. Main executable skipped."; \
	fi

# Compile .c files into standard .o objects
$(OBJDIR)/%.o: $(SRCDIR)/%.c | $(OBJDIR)
	$(CC) $(CFLAGS) -c $< -o $@

# Support rules to create directories if they don't exist
$(OBJDIR):
	mkdir -p $(OBJDIR)

$(BINDIR):
	mkdir -p $(BINDIR)

# Run the standard program
run: all
	@if [ -f ./$(TARGET_NAME) ]; then \
		echo "--- Running with active Sanitizers ---"; \
		./$(TARGET_NAME); \
	else \
		echo "Error: compile the main executable first."; \
	fi

# Compile and run the Knapsack example
$(EX_KNAPSACK_BIN): $(EX_KNAPSACK_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

knapsack: $(EX_KNAPSACK_BIN)

run-knapsack: knapsack
	@echo "--- Running Knapsack example ---"
	./$(EX_KNAPSACK_BIN)

# Compile and run the TSP example
$(EX_TSP_BIN): $(EX_TSP_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

tsp: $(EX_TSP_BIN)

run-tsp: tsp
	@echo "--- Running TSP example ---"
	./$(EX_TSP_BIN)

# Compile and run the Heterogeneous example
$(EX_HETEROGENEOUS_BIN): $(EX_HETEROGENEOUS_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

heterogeneous: $(EX_HETEROGENEOUS_BIN)

run-heterogeneous: heterogeneous
	@echo "--- Running Heterogeneous example ---"
	./$(EX_HETEROGENEOUS_BIN)

# Compile and run the Genetic Programming example
$(EX_GP_BIN): $(EX_GP_SRC) $(OBJS) | $(BINDIR)
	@mkdir -p $(dir $@)
	$(CC) $(CFLAGS) $< $(OBJS) -o $@ $(LDFLAGS)

gp: $(EX_GP_BIN)

run-gp: gp
	@echo "--- Running Genetic Programming example ---"
	./$(EX_GP_BIN)


# Format code with clang-format (Google style)
format:
	clang-format -style="{BasedOnStyle: Google, IndentWidth: 4, TabWidth: 4}" -i src/*.c include/*.h tests/*.c examples/knapsack/*.c examples/tsp/*.c examples/heterogeneous/*.c examples/genetic_programming/*.c
	@echo "-> Code formatted according to Google style guidelines."

# Generate the Code Coverage report (requires lcov installed: sudo apt install lcov)
coverage:
	@echo "--- Cleaning and recompiling for code coverage ---"
	@$(MAKE) clean
	@echo "--- Compiling with coverage flags ---"
	@$(MAKE) CFLAGS="$(CFLAGS) --coverage" LDFLAGS="$(LDFLAGS) --coverage" test
	@echo "--- Extracting metrics and generating HTML report ---"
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
	@echo "-> Code coverage report generated successfully!"
	@echo "-> Open file: coverage_report/html/index.html in your browser."


.PHONY: tidy compile-db

TIDY_SRCS := $(wildcard src/*.c)
TIDY_EXS  := $(wildcard examples/*/*.c)

# Rigenera compile_commands.json senza toccare coverage o output
compile-db:
	bear -- $(MAKE) -B all

# Esegue solo l'analisi statica usando il database esistente
tidy:
	@test -f compile_commands.json || $(MAKE) compile-db
	clang-tidy -p . $(TIDY_SRCS) $(TIDY_EXS)

	
# Full cleanup
clean:
	rm -rf $(OBJDIR) $(BINDIR) $(TARGET_NAME) coverage_report *.gcno *.gcda *.info *.csv *.png examples/heterogeneous/*.csv examples/heterogeneous/*.png
	@echo "-> Cleanup complete."