# simphy-x build
CC ?= gcc
DEPS ?= $(CURDIR)/deps
CFLAGS ?= -O2 -std=gnu11 -Wall -Wextra -Wno-unused-parameter -ffp-contract=off -fno-fast-math
CPPFLAGS := -I$(DEPS)/usr/include -I$(DEPS)/usr/include/x86_64-linux-gnu
LDFLAGS := -L$(DEPS)/usr/lib/x86_64-linux-gnu
STATIC_LIBS := -Wl,-Bstatic -lgsl -lgslcblas -lsqlite3 -lmpfr -lgmp -Wl,-Bdynamic
LIBS := $(STATIC_LIBS) -lm -ldl -lpthread

SRC := $(wildcard src/*.c)
OBJ := $(patsubst src/%.c,build/%.o,$(SRC))
BIN := bin/simphy-x
DYNBIN := bin/simphy-x-dynamic

# default: bin/simphy-x is the fully static x86-64 Linux binary (glibc/libm, GSL, MPFR, GMP, SQLite
# baked in): runs on any x86-64 Linux without installing anything and gives identical output on
# every machine.  `make dynamic` builds bin/simphy-x-dynamic against the host's glibc instead.
all: $(BIN)

$(BIN): $(OBJ)
	@mkdir -p bin
	$(CC) $(CFLAGS) $(LDFLAGS) -static $^ -o $@ -Wl,--whole-archive -lpthread -Wl,--no-whole-archive -lgsl -lgslcblas -lsqlite3 -lmpfr -lgmp -lm -ldl 2>&1 | grep -v "dlopen' in statically linked\|unixDlOpen" || true
	@test -x $@ && echo "built $@ (static, portable)"

static: $(BIN)

dynamic: $(DYNBIN)

$(DYNBIN): $(OBJ)
	@mkdir -p bin
	$(CC) $(CFLAGS) $(LDFLAGS) $^ -o $@ $(LIBS)

build/%.o: src/%.c src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) -c $< -o $@

# Self-checking build: every lineage-count vector and every result of a lean series is compared,
# bit for bit, with what the functions of release 1.0.0 compute (a difference aborts).  It is slow
# and needs the memory of the release; run it on any fast-mode command, e.g. through
# tests/verify_identity.py --new bin/simphy-x-selfcheck.
SCBIN := bin/simphy-x-selfcheck
selfcheck: $(SCBIN)
$(SCBIN): $(SRC) src/*.h
	@mkdir -p bin
	$(CC) $(CFLAGS) -DSX_SELFCHECK $(CPPFLAGS) $(LDFLAGS) -static $(SRC) -o $@ -Wl,--whole-archive -lpthread -Wl,--no-whole-archive -lgsl -lgslcblas -lsqlite3 -lmpfr -lgmp -lm -ldl 2>&1 | grep -v "dlopen' in statically linked\|unixDlOpen" || true
	@test -x $@ && echo "built $@"

TESTSRC := src/sx_unif.c src/sx_coal.c src/sx_common.c src/sx_rng.c
TESTLIBS := -Wl,-Bstatic -lgsl -lgslcblas -lmpfr -lgmp -Wl,-Bdynamic -lm -lpthread

build/unif_test: tests/unif_test.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) $(LDFLAGS) $< $(TESTSRC) -o $@ $(TESTLIBS)
build/bridge_exact_test: tests/bridge_exact_test.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) $(LDFLAGS) $< $(TESTSRC) -o $@ $(TESTLIBS)
build/bridge_vs_inversion: tests/bridge_vs_inversion.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) $(LDFLAGS) $< $(TESTSRC) -o $@ $(TESTLIBS)
build/simphy_cdf_check: tests/simphy_cdf_check.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) $(LDFLAGS) $< $(TESTSRC) -o $@ $(TESTLIBS)
build/compat_prob_test: tests/compat_prob_test.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) $(LDFLAGS) $< $(TESTSRC) -o $@ $(TESTLIBS)

# lean_test includes src/sx_unif.c itself (it compares static functions of that file)
build/lean_test: tests/lean_test.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) -Wno-unused-function $(CPPFLAGS) $(LDFLAGS) $< $(filter-out src/sx_unif.c,$(TESTSRC)) -o $@ $(TESTLIBS)

# compat_mpfr_test includes src/sx_coal.c itself and carries the release form of its MPFR sampler
build/compat_mpfr_test: tests/compat_mpfr_test.c $(TESTSRC) src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) -Wno-unused-function $(CPPFLAGS) $(LDFLAGS) $< $(filter-out src/sx_coal.c,$(TESTSRC)) -o $@ $(TESTLIBS)

build/f8_test: tests/f8_test.c src/sx_common.c src/*.h
	@mkdir -p build
	$(CC) $(CFLAGS) $(CPPFLAGS) $< src/sx_common.c -o $@ -lm -lpthread

tests: build/unif_test build/bridge_exact_test build/bridge_vs_inversion build/simphy_cdf_check build/compat_prob_test build/lean_test build/f8_test build/compat_mpfr_test

# SimPhy 1.0.2 built from the upstream tag (git submodule upstream/SimPhy): the reference for `make check`
ORACLE := upstream/SimPhy/bin/simphy_ref
UPSRC := $(addprefix upstream/SimPhy/src/,main.c num_methods.c sampling.c sql_managing.c trees.c)

oracle: $(ORACLE)

$(ORACLE):
	@test -f upstream/SimPhy/src/trees.c || { echo "upstream/SimPhy is empty: run 'git submodule update --init'" >&2; exit 1; }
	@mkdir -p $(dir $@)
	$(CC) -O2 -w $(CPPFLAGS) $(LDFLAGS) $(UPSRC) -o $@ $(LIBS)

# numerics unit test + byte-exact matrix against the reference build
check: $(BIN) $(ORACLE) build/unif_test build/lean_test build/f8_test build/compat_mpfr_test
	./build/unif_test
	./build/lean_test 2000 1 300
	./build/f8_test 2
	./build/compat_mpfr_test 300
	tests/verify_compat.sh /tmp/simphy-x-verify 1 4

# Windows x86-64: cross-compiled with MinGW-w64 against static GSL, MPFR, GMP
# and SQLite built for MinGW under $(MINGW_PREFIX).
MINGW_CC ?= x86_64-w64-mingw32-gcc-posix
MINGW_PREFIX ?= /opt/mingw
windows: bin/simphy-x.exe
bin/simphy-x.exe: $(SRC)
	@mkdir -p bin
	$(MINGW_CC) $(CFLAGS) -I$(MINGW_PREFIX)/include $(SRC) -o $@ -static -L$(MINGW_PREFIX)/lib \
	  -lgsl -lgslcblas -lsqlite3 -lmpfr -lgmp -lpthread -lm
.PHONY: windows

PREFIX ?= /usr/local

install: $(BIN)
	install -d $(DESTDIR)$(PREFIX)/bin
	install -m 755 $(BIN) $(DESTDIR)$(PREFIX)/bin/simphy-x

clean:
	rm -rf build bin

.PHONY: all clean tests check install static dynamic oracle selfcheck
