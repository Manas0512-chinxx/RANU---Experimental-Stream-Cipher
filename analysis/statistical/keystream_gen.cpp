// keystream_gen.cpp -- writes raw RANU keystream bytes to stdout.
// Fixed key/nonce (printed to stderr for reproducibility), counter increments per block.
// usage: ./keystream_gen <rounds> [num_bytes_or_"inf"]
//
// Feed into PractRand:  ./keystream_gen 6 inf | ./RNG_test stdin -tlmin 1KB -tlmax 64GB -te 1
// Feed into NIST STS:   ./keystream_gen 6 25000000 > input.bin   (then point assess at input.bin)
#include "ranu_core.h"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>

#ifdef _WIN32
#include <io.h>
#include <fcntl.h>
#endif

int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s <rounds> [num_bytes|inf]\n", argv[0]); return 1; }
    int rounds = atoi(argv[1]);
    bool infinite = (argc < 3) || (std::string(argv[2]) == "inf");
    unsigned long long limit = infinite ? 0 : strtoull(argv[2], nullptr, 10);

#ifdef _WIN32
    _setmode(_fileno(stdout), _O_BINARY);
#endif

    // Fixed, disclosed key/nonce -- deterministic and reproducible.
    u32 key[8]   = {0x00010203u,0x04050607u,0x08090a0bu,0x0c0d0e0fu,0x10111213u,0x14151617u,0x18191a1bu,0x1c1d1e1fu};
    u32 nonce[3] = {0xaabbccddu,0x11223344u,0x55667788u};
    fprintf(stderr, "# RANU keystream: rounds=%d key=", rounds);
    for (int i = 0; i < 8; ++i) fprintf(stderr, "%08x", key[i]);
    fprintf(stderr, " nonce=");
    for (int i = 0; i < 3; ++i) fprintf(stderr, "%08x", nonce[i]);
    fprintf(stderr, " limit=%s\n", infinite ? "unbounded (piped)" : argv[2]);

    unsigned long long written = 0;
    u32 ctr = 0;
    const int BUFBLOCKS = 4096;
    static u32 buf[BUFBLOCKS][16];
    while (infinite || written < limit) {
        int n = BUFBLOCKS;
        for (int b = 0; b < n; ++b) {
            ranu_block(buf[b], key, nonce, ctr, rounds);
            ++ctr; // wraps mod 2^32, fine for this purpose
        }
        size_t bytes = (size_t)n * 64;
        if (!infinite && written + bytes > limit) bytes = (size_t)(limit - written);
        fwrite(buf, 1, bytes, stdout);
        written += bytes;
        if (!infinite && written >= limit) break;
    }
    fflush(stdout);
    fprintf(stderr, "# wrote %llu bytes\n", written);
    return 0;
}
