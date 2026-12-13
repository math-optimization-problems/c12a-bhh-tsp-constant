CC ?= gcc
CFLAGS_FE = -O3 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math -Wall -Wextra -Wno-unknown-pragmas -pthread
CFLAGS_AU = -O2 -std=c11 -fno-fast-math -ffp-contract=off -frounding-math -Wall -Wextra -Wno-unknown-pragmas
LDFLAGS   = -lm

.PHONY: all clean

all: c12a_strip_mdp_cpu c12a_table_audit verify_c12a

c12a_strip_mdp_cpu: c12a_strip_mdp_cpu.c
	$(CC) $(CFLAGS_FE) $< $(LDFLAGS) -o $@

c12a_table_audit: c12a_table_audit.c
	$(CC) $(CFLAGS_AU) $< $(LDFLAGS) -o $@

verify_c12a: verify_c12a.c
	$(CC) $(CFLAGS_FE) $< $(LDFLAGS) -o $@

clean:
	rm -f c12a_strip_mdp_cpu c12a_table_audit verify_c12a
