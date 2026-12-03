all := libareole
LDLIBS-libareole := -lm
LDFLAGS-libareole-Darwin := -undefined dynamic_lookup
PC_FILES := areole.pc

WASM_SRCS := src/areole.c npm/wasm/areole_wasm.c
WASM_GLOBAL_BASE := 1769472
NPM_BUILD_DEPS := wasm

AREOLE_PART_SRCS := src/areole.c src/areole_internal.h src/ar_math.c src/ar_occ.c src/ar_pool.c src/ar_populate.c src/ar_solver.c src/ar_probe.c
TEST_SRC_DIR := tests
TEST_BIN_DIR := bin
TESTS := test_areole test_glsl bench_areole
TEST_DEPS :=
TEST_LDLIBS := -lm
TEST_SRCS-test_areole := src/areole.c
TEST_LDLIBS-test_areole = -L../libstele/lib -Wl,-rpath,'$$ORIGIN/../../libstele/lib' -lstele ${LDLIBS_PTHREAD}
TEST_SRCS-bench_areole := src/areole.c
TEST_LDLIBS-bench_areole = ${TEST_LDLIBS-test_areole}

include ttypt/include.mk

CFLAGS := -I./include -I../libislet/include -O2 -Wno-overlength-strings ${CFLAGS} $(EXTRA_CFLAGS)

sync-npm-headers: include/ttypt/areole.h include/ttypt/areole_glsl.h
	@install -d npm/include/ttypt
	@install -m 644 include/ttypt/areole.h include/ttypt/areole_glsl.h npm/include/ttypt/

all: sync-npm-headers

wasm: sync-npm-headers ${wasmtarget}
	@install -m 644 npm/dist/areole.wasm npm/dist/chunk.wasm

bin/test_areole${EXE} bin/bench_areole${EXE}: $(AREOLE_PART_SRCS) include/ttypt/areole.h
bin/test_glsl${EXE}: include/ttypt/areole_glsl.h

test: all test-suite

bench: all bin/bench_areole${EXE}
	./bin/bench_areole${EXE}

clean-extra::
	rm -rf bin npm/build npm/dist/*.wasm

.PHONY: all sync-npm-headers test bench wasm
