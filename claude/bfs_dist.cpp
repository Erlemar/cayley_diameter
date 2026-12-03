// Exact BFS distances in Cay(S_n, wrapped consecutive 4-cycles, both directions).
// Writes dist table (uint8 per permutation, indexed by Lehmer rank) to a file.
// Usage: bfs_dist N out.bin
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <omp.h>
typedef unsigned long long u64;
static int N;
static u64 FACT[21];
static inline void unrank(u64 r, int *arr) {
    // Lehmer code: digit i (0..N-1) = number of smaller elements to the right of position i
    int avail[16];
    for (int i = 0; i < N; i++) avail[i] = i;
    int m = N;
    for (int i = 0; i < N; i++) {
        u64 f = FACT[N - 1 - i];
        int d = (int)(r / f); r -= d * f;
        arr[i] = avail[d];
        for (int j = d; j < m - 1; j++) avail[j] = avail[j + 1];
        m--;
    }
}
static inline u64 rankp(const int *arr) {
    u64 r = 0;
    for (int i = 0; i < N; i++) {
        int c = 0;
        for (int j = i + 1; j < N; j++) c += (arr[j] < arr[i]);
        r += c * FACT[N - 1 - i];
    }
    return r;
}
int main(int argc, char **argv) {
    N = atoi(argv[1]);
    FACT[0] = 1; for (int i = 1; i <= 20; i++) FACT[i] = FACT[i - 1] * i;
    u64 total = FACT[N];
    std::vector<uint8_t> dist(total, 255);
    int id[16]; for (int i = 0; i < N; i++) id[i] = i;
    dist[rankp(id)] = 0;
    int depth = 0;
    u64 visited = 1;
    while (true) {
        u64 added = 0;
        #pragma omp parallel for schedule(dynamic, 65536) reduction(+:added)
        for (long long r = 0; r < (long long)total; r++) {
            if (dist[r] != depth) continue;
            int arr[16], b[16];
            unrank((u64)r, arr);
            for (int s = 0; s < N; s++) {
                int p0 = s, p1 = (s + 1) % N, p2 = (s + 2) % N, p3 = (s + 3) % N;
                // left rotation: (a0,a1,a2,a3) -> (a1,a2,a3,a0)
                memcpy(b, arr, sizeof(int) * N);
                b[p0] = arr[p1]; b[p1] = arr[p2]; b[p2] = arr[p3]; b[p3] = arr[p0];
                u64 q = rankp(b);
                if (dist[q] == 255) { dist[q] = depth + 1; added++; }
                // right rotation
                b[p0] = arr[p3]; b[p1] = arr[p0]; b[p2] = arr[p1]; b[p3] = arr[p2];
                q = rankp(b);
                if (dist[q] == 255) { dist[q] = depth + 1; added++; }
            }
        }
        if (added == 0) break;
        // recount exactly (races may double count)
        u64 cnt = 0;
        #pragma omp parallel for reduction(+:cnt)
        for (long long r = 0; r < (long long)total; r++) cnt += (dist[r] == depth + 1);
        depth++;
        visited += cnt;
        fprintf(stderr, "n=%d depth %d: %llu states (cum %llu)\n", N, depth, cnt, visited);
    }
    fprintf(stderr, "n=%d diameter=%d total=%llu complete=%d\n", N, depth, visited, (int)(visited == total));
    FILE *f = fopen(argv[2], "wb");
    fwrite(dist.data(), 1, total, f);
    fclose(f);
    return 0;
}
