// crosscheck.cpp -- independently confirms keystream_gen.cpp's output is really the real
// cipher's output and not a decoupled stand-in. Prints the first 64 bytes (rounds=6, block 0)
// using the exact same fixed key/nonce as keystream_gen.cpp's default -- compare by eye or diff
// against `./keystream_gen 6 64 | od -A n -t x1 | tr -d ' \n'`.
#include "ranu_core.h"
#include <cstdio>
int main(){
    u32 key[8]   = {0x00010203u,0x04050607u,0x08090a0bu,0x0c0d0e0fu,0x10111213u,0x14151617u,0x18191a1bu,0x1c1d1e1fu};
    u32 nonce[3] = {0xaabbccddu,0x11223344u,0x55667788u};
    u32 out[16];
    ranu_block(out, key, nonce, 0, 6);
    unsigned char* b = (unsigned char*)out;
    for (int i=0;i<64;i++) printf("%02x", b[i]);
    printf("\n");
}
