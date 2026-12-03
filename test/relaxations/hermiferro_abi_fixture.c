/* A JSON-only library and a binary v1 library for testing older ABI clients. */
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

uint32_t hermiferro_abi_version(void) { return 1; }

char *hermiferro_solve_json(const char *problem, size_t problem_len,
                            const char *settings, size_t settings_len) {
    const char *reply = getenv("HERMIFERRO_TEST_REPLY");
    if (!problem || !problem_len || !settings || !settings_len || !reply) return NULL;
    char *out = malloc(strlen(reply) + 1);
    if (out) strcpy(out, reply);
    return out;
}

void hermiferro_string_free(char *out) { free(out); }

#ifdef BINARY_V1
uint32_t hermiferro_supports_binary_abi(void) { return 1; }

struct problem_v1 {
    size_t nrows, ncols, nnz;
    const size_t *row, *col;
    const double *value, *b, *c;
    const int64_t *blocks;
    size_t num_blocks;
    const size_t *hermitian_blocks;
    size_t num_hermitian_blocks, zero_rows;
    double objective_offset;
    int8_t source_objective_sign;
};

struct result {
    const char *meta;
    const double *x;
    size_t x_len;
    const double *s;
    size_t s_len;
    const double *z;
    size_t z_len;
};

int hermiferro_solve_binary(const struct problem_v1 *p, const char *settings,
                            size_t len, struct result *out) {
    /* min x + 3 subject to x == 2 */
    if (!p || !settings || !len || !out ||
        p->nrows != 1 || p->ncols != 1 || p->nnz != 1 ||
        !p->row || !p->col || !p->value || !p->b || !p->c ||
        p->row[0] != 0 || p->col[0] != 0 || p->value[0] != 1 ||
        p->b[0] != 2 || p->c[0] != 1 || p->num_blocks || p->blocks ||
        p->num_hermitian_blocks || p->hermitian_blocks || p->zero_rows != 1 ||
        p->objective_offset != 3 || p->source_objective_sign != 1) return 1;

    static const double x = 2, z = -1;
    *out = (struct result){
        .meta = getenv("HERMIFERRO_TEST_REPLY"),
        .x = &x, .x_len = 1, .z = &z, .z_len = 1
    };
    return 0;
}

/* The v1 fixture returns borrowed storage. */
void hermiferro_binary_result_free(struct result *out) { (void)out; }
#endif
