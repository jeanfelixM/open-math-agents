#include <algorithm>
#include <cstdint>

// A and N in the orbit-indicator basis. All exposed inputs are array buffers.
extern "C" void long_cycle_rows(int n, int count, int dimension,
        const uint8_t* permutations, const int32_t* representatives,
        const int32_t* orbit, int64_t* connected, int64_t* perturbation) {
    for (int i = 0; i < dimension; ++i) {
        const uint8_t* row = permutations + n * representatives[i];
        int inverse[32], relative[32];
        for (int k = 0; k < n; ++k) inverse[row[k]] = k;
        for (int j = 0; j < count; ++j) {
            const uint8_t* col = permutations + j*n;
            for (int k = 0; k < n; ++k) relative[k] = inverse[col[k]];
            uint32_t seen = 0;
            const uint32_t full = (uint32_t(1) << n) - 1;
            while (seen != full) {
                int next = __builtin_ctz(full ^ seen);
                int len = 0;
                do {
                    seen |= uint32_t(1) << next;
                    ++len;
                    next = relative[next];
                } while (!(seen & (uint32_t(1) << next)));
                if (len <= n/2) continue;
                const int dest = i * dimension + orbit[j];
                if (len == n) ++connected[dest];
                else {
                    const int defect = n-len;
                    perturbation[dest] += defect*defect+defect+1;
                }
                break;
            }
        }
    }
}
