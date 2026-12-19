/* Optional helpers for ora_numeric (CMake option ORA_NONTEMPORAL, x86-64 with SSE2).
   They write val without reading it into the cache first. */
#include <emmintrin.h>
#include <stdint.h>
#include <string.h>

#if defined(__clang__)
#pragma float_control(precise, on) /* keep 0.0 + x: it turns -0.0 into +0.0 */
#endif

static void stream_one(double *dst, double x) {
  long long bits;
  x = 0.0 + x;
  memcpy(&bits, &x, sizeof bits);
  _mm_stream_si64((long long *)dst, bits);
}

/* dst[k] = 0.0 + src[k] for k = 0..n-1; dst needs only 8-byte alignment. */
void ora_stream_add0(double *dst, const double *src, int n) {
  const __m128d zero = _mm_setzero_pd();
  int k = 0;
  if (n > 0 && ((uintptr_t)dst & 15)) stream_one(dst, src[k++]);
  for (; k+1 < n; k += 2) _mm_stream_pd(dst+k, _mm_add_pd(zero, _mm_loadu_pd(src+k)));
  if (k < n) stream_one(dst+k, src[k]);
}

void ora_store_fence(void) { _mm_sfence(); }

