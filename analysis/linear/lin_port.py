import os
"""Python port of lin.h, for use in the trail-search bookkeeping (easier to get the backward
mask algebra right in Python first). Cross-verified against the C++ version before trusting it."""

def eval_general(N, Gx, Gy, Gz):
    A = [1.0, 0.0]
    for i in range(N):
        gx = (Gx >> i) & 1
        gy = (Gy >> i) & 1
        gz = (Gz >> i) & 1
        nA = [0.0, 0.0]
        for c in (0, 1):
            if A[c] == 0:
                continue
            for xi in (0, 1):
                for yi in (0, 1):
                    zi = xi ^ yi ^ c
                    sign_exp = (gx & xi) ^ (gy & yi) ^ (gz & zi)
                    cp = (xi & yi) | (xi & c) | (yi & c)
                    nA[cp] += A[c] * (-1.0 if sign_exp else 1.0)
        A = nA
    S = A[0] + A[1]
    return S / (1 << N) / (1 << N)


def eval_const(N, Gx, Gz, yc):
    A = [1.0, 0.0]
    for i in range(N):
        gx = (Gx >> i) & 1
        gz = (Gz >> i) & 1
        yi = (yc >> i) & 1
        nA = [0.0, 0.0]
        for c in (0, 1):
            if A[c] == 0:
                continue
            for xi in (0, 1):
                zi = xi ^ yi ^ c
                sign_exp = (gx & xi) ^ (gz & zi)
                cp = (xi & yi) | (xi & c) | (yi & c)
                nA[cp] += A[c] * (-1.0 if sign_exp else 1.0)
        A = nA
    S = A[0] + A[1]
    return S / (1 << N)


if __name__ == "__main__":
    import subprocess, random
    here = os.path.dirname(os.path.abspath(__file__))
    random.seed(55)
    cpp = r'''
#include "lin.h"
#include <cstdio>
#include <cstdlib>
int main(int argc,char**argv){
    int mode=atoi(argv[1]);
    if(mode==0){
        u32 gx=strtoul(argv[2],0,10), gy=strtoul(argv[3],0,10), gz=strtoul(argv[4],0,10);
        printf("%.18Lg\n", LIN<32>::eval(gx,gy,gz));
    } else {
        u32 gx=strtoul(argv[2],0,10), gz=strtoul(argv[3],0,10), yc=strtoul(argv[4],0,10);
        printf("%.18Lg\n", LIN<32>::eval_const(gx,gz,yc));
    }
}
'''
    import tempfile
    tmp = tempfile.mkdtemp(prefix="ranu_lin_")
    src = os.path.join(tmp, "lincheck.cpp")
    binp = os.path.join(tmp, "lincheck")
    open(src, "w").write(cpp)
    subprocess.run(["g++", "-O2", "-std=c++17", src, "-o", binp, "-I" + here], check=True)

    bad = 0
    for t in range(30):
        gx, gy, gz = random.getrandbits(32), random.getrandbits(32), random.getrandbits(32)
        py = eval_general(32, gx, gy, gz)
        cppv = float(subprocess.run([binp, "0", str(gx), str(gy), str(gz)], capture_output=True, text=True, check=True).stdout)
        if abs(py - cppv) > 1e-9:
            bad += 1
            print("MISMATCH general", gx, gy, gz, py, cppv)
    for t in range(30):
        gx, gz, yc = random.getrandbits(32), random.getrandbits(32), random.getrandbits(32)
        py = eval_const(32, gx, gz, yc)
        cppv = float(subprocess.run([binp, "1", str(gx), str(gz), str(yc)], capture_output=True, text=True, check=True).stdout)
        if abs(py - cppv) > 1e-9:
            bad += 1
            print("MISMATCH const", gx, gz, yc, py, cppv)
    import shutil; shutil.rmtree(tmp, ignore_errors=True)
    print(f"Python port vs verified C++: 60 cases, mismatches={bad}")
    print("RESULT:", "PASS" if bad == 0 else "FAIL")
