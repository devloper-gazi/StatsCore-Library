/**
 * @file test_thread_safety.c
 * @brief Thread safety tests for StatsCore
 */

#include <statscore/statscore.h>
#include <stdio.h>
#include <stdlib.h>
#include <pthread.h>
#include <math.h>

#define NUM_THREADS 10
#define ITERATIONS_PER_THREAD 1000

typedef struct {
    int thread_id;
    int errors;
} thread_data_t;

void *thread_worker(void *arg) {
    thread_data_t *data = (thread_data_t *)arg;
    int tid = data->thread_id;
    data->errors = 0;

    for (int i = 0; i < ITERATIONS_PER_THREAD; i++) {
        /* Use thread-dependent but deterministic values */
        double x = 0.1 + 0.05 * tid + 0.001 * i;
        double a = 2.0 + 0.1 * tid;
        double b = 3.0 + 0.1 * (NUM_THREADS - tid);

        /* Test incomplete beta */
        double ib = statscore_incomplete_beta(x, a, b);
        if (isnan(ib) || ib < 0.0 || ib > 1.0) {
            data->errors++;
        }

        /* Test incomplete gamma */
        double s = 1.0 + 0.5 * tid;
        double ig = statscore_incomplete_gamma(s, x * 10.0);
        if (isnan(ig) || ig < 0.0 || ig > 1.0) {
            data->errors++;
        }

        /* Test normal CDF */
        double z = -3.0 + 6.0 * x;
        double ncdf = statscore_normal_cdf(z);
        if (isnan(ncdf) || ncdf < 0.0 || ncdf > 1.0) {
            data->errors++;
        }

        /* Test Bessel functions */
        double bj = statscore_bessel_j(tid % 5, x * 5.0);
        if (isnan(bj)) {
            data->errors++;
        }
    }

    return NULL;
}

int main(void) {
    pthread_t threads[NUM_THREADS];
    thread_data_t thread_data[NUM_THREADS];

    printf("Thread Safety Test\n");
    printf("==================\n");
    printf("Threads: %d\n", NUM_THREADS);
    printf("Iterations per thread: %d\n", ITERATIONS_PER_THREAD);
    printf("Total operations: %d\n\n", NUM_THREADS * ITERATIONS_PER_THREAD);

    /* Create threads */
    for (int i = 0; i < NUM_THREADS; i++) {
        thread_data[i].thread_id = i;
        thread_data[i].errors = 0;

        if (pthread_create(&threads[i], NULL, thread_worker, &thread_data[i]) != 0) {
            fprintf(stderr, "Error creating thread %d\n", i);
            return 1;
        }
    }

    /* Wait for threads to complete */
    for (int i = 0; i < NUM_THREADS; i++) {
        pthread_join(threads[i], NULL);
    }

    /* Check results */
    int total_errors = 0;
    for (int i = 0; i < NUM_THREADS; i++) {
        printf("Thread %d: %d errors\n", i, thread_data[i].errors);
        total_errors += thread_data[i].errors;
    }

    printf("\n");
    if (total_errors == 0) {
        printf("Thread safety test PASSED\n");
        return 0;
    } else {
        printf("Thread safety test FAILED with %d errors\n", total_errors);
        return 1;
    }
}
