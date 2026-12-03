#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <omp.h>

int read_num_dims(const char *filename);
int *read_dims(const char *filename, int num_dims);
float *read_array(const char *filename, const int *dims, int num_dims);
int product(const int *dims, int num_dims);

#define HEALTHY  0
#define INFECTED 1
#define IMMUNE   2

static unsigned int rng_state;

#pragma omp threadprivate(rng_state)

static void rng_seed(unsigned int s) { rng_state = s ? s : 1; }

static float rng_float(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 17;
    rng_state ^= rng_state << 5;
    return (float)rng_state / 4294967296.0f;
}

static int rng_int(int n) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 17;
    rng_state ^= rng_state << 5;
    return (int)(rng_state % (unsigned)n);
}

//one simulatio
int run_simulation(const float *density, int N, int R, int rec_time)
{
    int total = N * N;
    int *state = calloc(total, sizeof(int));
    int *timer = calloc(total, sizeof(int));

    int patient_zero = rng_int(total);
    state[patient_zero] = INFECTED;
    timer[patient_zero] = 0;
    int infected_amount = 1;

    int still_infected = 1;
    while (still_infected) {
        int *next = calloc(total, sizeof(int));

        for (int y = 0; y < N; y++) {
            for (int x = 0; x < N; x++) {
                int src = y * N + x;
                if (state[src] != INFECTED) continue;

                for (int dy = -R; dy <= R; dy++) {
                    for (int dx = -R; dx <= R; dx++) {
                        int distance = abs(dx) + abs(dy);
                        if (distance == 0 || distance > R) continue;

                        int ny = y + dy, nx = x + dx;
                        if (ny < 0 || ny >= N) continue;
                        if (nx < 0 || nx >= N) continue;

                        int tgt = ny * N + nx;
                        if (state[tgt] != HEALTHY) continue;

                        float p = density[tgt] / (float)distance;
                        if (rng_float() < p) next[tgt] = 1;
                    }
                }
            }
        }

        for (int i = 0; i < total; i++) {
            if (state[i] == INFECTED) {
                timer[i]++;
                if (timer[i] >= rec_time) state[i] = IMMUNE;
            }
        }

        for (int i = 0; i < total; i++) {
            if (next[i] == 1 && state[i] == HEALTHY) {
                state[i] = INFECTED;
                timer[i] = 0;
                infected_amount++;
            }
        }

        free(next);

        still_infected = 0;
        for (int i = 0; i < total; i++)
            if (state[i] == INFECTED) { still_infected = 1; break; }
    }

    free(state);
    free(timer);
    return infected_amount;
}

int main(int argc, char **argv)
{
    if (argc != 5) {
        fprintf(stderr, "usage: %s R REC_TIME MAX_RUNS infile\n", argv[0]);
        return 1;
    }
    int R        = atoi(argv[1]);
    int rec_time = atoi(argv[2]);
    int max_runs = atoi(argv[3]);
    const char *infile = argv[4];

    int ndims = read_num_dims(infile);
    int *dims = read_dims(infile, ndims);
    int N = dims[0];
    float *density = read_array(infile, dims, ndims);

    double t0 = omp_get_wtime();
    long total = 0;

    #pragma omp parallel reduction(+:total)
    {
        rng_seed(201659794u + (unsigned)omp_get_thread_num() * 7919u);

        #pragma omp for schedule(dynamic)
        for (int run = 0; run < max_runs; run++)
            total += run_simulation(density, N, R, rec_time);
    }

    double t1 = omp_get_wtime();

    printf("AVERAGE CELLS INFECTED: %f\n", (double)total / max_runs);
    printf("TOTAL TIME TAKEN: %f\n", t1 - t0);

    free(dims);
    free(density);
    return 0;
}