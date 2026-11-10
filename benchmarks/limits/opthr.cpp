// opthr.cpp: measured throughput of the instructions the kernels are made of, on this CPU.
// Each test runs 12 independent copies of one instruction per iteration; ops per cycle = 12 / (cycles per iteration).
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
__attribute__((noinline)) static uint64_t chain(uint64_t n) {
  uint64_t x = 3;
  for (uint64_t i = 0; i < n; ++i) { x *= x | 1; asm volatile("" : "+r"(x)); }
  return x;
}
static double hz;
alignas(64) static unsigned char mem[8192];

#define REG12(OP) \
  OP " %%ymm15, %%ymm0, %%ymm0\n" OP " %%ymm15, %%ymm1, %%ymm1\n" OP " %%ymm15, %%ymm2, %%ymm2\n" \
  OP " %%ymm15, %%ymm3, %%ymm3\n" OP " %%ymm15, %%ymm4, %%ymm4\n" OP " %%ymm15, %%ymm5, %%ymm5\n" \
  OP " %%ymm15, %%ymm6, %%ymm6\n" OP " %%ymm15, %%ymm7, %%ymm7\n" OP " %%ymm15, %%ymm8, %%ymm8\n" \
  OP " %%ymm15, %%ymm9, %%ymm9\n" OP " %%ymm15, %%ymm10, %%ymm10\n" OP " %%ymm15, %%ymm11, %%ymm11\n"
#define MEM12(OP) \
  OP " 0(%%rsi), %%ymm0, %%ymm0\n" OP " 32(%%rsi), %%ymm1, %%ymm1\n" OP " 64(%%rsi), %%ymm2, %%ymm2\n" \
  OP " 96(%%rsi), %%ymm3, %%ymm3\n" OP " 128(%%rsi), %%ymm4, %%ymm4\n" OP " 160(%%rsi), %%ymm5, %%ymm5\n" \
  OP " 192(%%rsi), %%ymm6, %%ymm6\n" OP " 224(%%rsi), %%ymm7, %%ymm7\n" OP " 256(%%rsi), %%ymm8, %%ymm8\n" \
  OP " 288(%%rsi), %%ymm9, %%ymm9\n" OP " 320(%%rsi), %%ymm10, %%ymm10\n" OP " 352(%%rsi), %%ymm11, %%ymm11\n"
#define SX12R \
  "vpmovsxbw %%xmm15, %%ymm0\n vpmovsxbw %%xmm15, %%ymm1\n vpmovsxbw %%xmm15, %%ymm2\n vpmovsxbw %%xmm15, %%ymm3\n" \
  "vpmovsxbw %%xmm15, %%ymm4\n vpmovsxbw %%xmm15, %%ymm5\n vpmovsxbw %%xmm15, %%ymm6\n vpmovsxbw %%xmm15, %%ymm7\n" \
  "vpmovsxbw %%xmm15, %%ymm8\n vpmovsxbw %%xmm15, %%ymm9\n vpmovsxbw %%xmm15, %%ymm10\n vpmovsxbw %%xmm15, %%ymm11\n"
#define SX12M \
  "vpmovsxbw 0(%%rsi), %%ymm0\n vpmovsxbw 16(%%rsi), %%ymm1\n vpmovsxbw 32(%%rsi), %%ymm2\n vpmovsxbw 48(%%rsi), %%ymm3\n" \
  "vpmovsxbw 64(%%rsi), %%ymm4\n vpmovsxbw 80(%%rsi), %%ymm5\n vpmovsxbw 96(%%rsi), %%ymm6\n vpmovsxbw 112(%%rsi), %%ymm7\n" \
  "vpmovsxbw 128(%%rsi), %%ymm8\n vpmovsxbw 144(%%rsi), %%ymm9\n vpmovsxbw 160(%%rsi), %%ymm10\n vpmovsxbw 176(%%rsi), %%ymm11\n"
#define LD12 \
  "vmovdqu 0(%%rsi), %%ymm0\n vmovdqu 32(%%rsi), %%ymm1\n vmovdqu 64(%%rsi), %%ymm2\n vmovdqu 96(%%rsi), %%ymm3\n" \
  "vmovdqu 128(%%rsi), %%ymm4\n vmovdqu 160(%%rsi), %%ymm5\n vmovdqu 192(%%rsi), %%ymm6\n vmovdqu 224(%%rsi), %%ymm7\n" \
  "vmovdqu 256(%%rsi), %%ymm8\n vmovdqu 288(%%rsi), %%ymm9\n vmovdqu 320(%%rsi), %%ymm10\n vmovdqu 352(%%rsi), %%ymm11\n"
#define ST12 \
  "vmovdqu %%ymm0, 0(%%rsi)\n vmovdqu %%ymm1, 32(%%rsi)\n vmovdqu %%ymm2, 64(%%rsi)\n vmovdqu %%ymm3, 96(%%rsi)\n" \
  "vmovdqu %%ymm4, 128(%%rsi)\n vmovdqu %%ymm5, 160(%%rsi)\n vmovdqu %%ymm6, 192(%%rsi)\n vmovdqu %%ymm7, 224(%%rsi)\n" \
  "vmovdqu %%ymm8, 256(%%rsi)\n vmovdqu %%ymm9, 288(%%rsi)\n vmovdqu %%ymm10, 320(%%rsi)\n vmovdqu %%ymm11, 352(%%rsi)\n"
#define ST12X \
  "vmovdqu %%xmm0, 0(%%rsi)\n vmovdqu %%xmm1, 32(%%rsi)\n vmovdqu %%xmm2, 64(%%rsi)\n vmovdqu %%xmm3, 96(%%rsi)\n" \
  "vmovdqu %%xmm4, 128(%%rsi)\n vmovdqu %%xmm5, 160(%%rsi)\n vmovdqu %%xmm6, 192(%%rsi)\n vmovdqu %%xmm7, 224(%%rsi)\n" \
  "vmovdqu %%xmm8, 256(%%rsi)\n vmovdqu %%xmm9, 288(%%rsi)\n vmovdqu %%xmm10, 320(%%rsi)\n vmovdqu %%xmm11, 352(%%rsi)\n"

#define TEST(NAME, BODY)                                                                          \
  __attribute__((noinline)) static void NAME(uint64_t n) {                                        \
    unsigned char *p = mem;                                                                       \
    asm volatile("vpcmpeqd %%ymm15, %%ymm15, %%ymm15\n vpsrlw $15, %%ymm15, %%ymm15\n"            \
                 "vpxor %%ymm0,%%ymm0,%%ymm0\n vpxor %%ymm1,%%ymm1,%%ymm1\n vpxor %%ymm2,%%ymm2,%%ymm2\n"   \
                 "vpxor %%ymm3,%%ymm3,%%ymm3\n vpxor %%ymm4,%%ymm4,%%ymm4\n vpxor %%ymm5,%%ymm5,%%ymm5\n"   \
                 "vpxor %%ymm6,%%ymm6,%%ymm6\n vpxor %%ymm7,%%ymm7,%%ymm7\n vpxor %%ymm8,%%ymm8,%%ymm8\n"   \
                 "vpxor %%ymm9,%%ymm9,%%ymm9\n vpxor %%ymm10,%%ymm10,%%ymm10\n vpxor %%ymm11,%%ymm11,%%ymm11\n" \
                 ".p2align 6\n1:\n" BODY "dec %%rcx\n jnz 1b\n vzeroupper\n"                       \
                 : "+c"(n), "+S"(p) : : "memory", "cc", "xmm0", "xmm1", "xmm2", "xmm3", "xmm4", "xmm5", "xmm6", "xmm7", \
                   "xmm8", "xmm9", "xmm10", "xmm11", "xmm15");                                    \
  }
TEST(t_vpaddw, REG12("vpaddw"))
TEST(t_vpsubw, REG12("vpsubw"))
TEST(t_vpsubusw, REG12("vpsubusw"))
TEST(t_vpaddusw, REG12("vpaddusw"))
TEST(t_vpaddsw, REG12("vpaddsw"))
TEST(t_vpmaxuw, REG12("vpmaxuw"))
TEST(t_vpmaxsw, REG12("vpmaxsw"))
TEST(t_vpaddb, REG12("vpaddb"))
TEST(t_vpsubusb, REG12("vpsubusb"))
TEST(t_vpmaxub, REG12("vpmaxub"))
TEST(t_vpmaxsb, REG12("vpmaxsb"))
TEST(t_vpcmpgtw, REG12("vpcmpgtw"))
TEST(t_vpor, REG12("vpor"))
TEST(t_vpaddw_m, MEM12("vpaddw"))
TEST(t_vpmaxuw_m, MEM12("vpmaxuw"))
TEST(t_sx_r, SX12R)
TEST(t_sx_m, SX12M)
TEST(t_load, LD12)
TEST(t_store, ST12)
TEST(t_store_x, ST12X)

static void run(const char *name, void (*f)(uint64_t)) {
  const uint64_t n = 200000000;
  double best = 1e9;
  for (int i = 0; i < 3; ++i) { const double t0 = now(); f(n); best = std::min(best, now() - t0); }
  const double cyc = best * hz / n;
  std::printf("%-12s %5.2f cycles / 12 ops   %4.2f per cycle\n", name, cyc, 12 / cyc);
}
int main() {
  double best = 1e9;
  for (int i = 0; i < 5; ++i) { const double t0 = now(); chain(300000000); best = std::min(best, now() - t0); }
  hz = 300000000.0 * 4 / best;
  std::printf("core frequency %.3f GHz\n", hz / 1e9);
#define R(X) run(#X, t_##X)
  R(vpaddw); R(vpsubw); R(vpsubusw); R(vpaddusw); R(vpaddsw); R(vpmaxuw); R(vpmaxsw); R(vpaddb); R(vpsubusb);
  R(vpmaxub); R(vpmaxsb); R(vpcmpgtw); R(vpor); R(vpaddw_m); R(vpmaxuw_m); R(sx_r); R(sx_m); R(load); R(store); R(store_x);
  return 0;
}
