/* macOS lacks <threads.h>. Supply only the once primitives XFOIL uses. */
#ifndef XFOIL_C_THREADS_SHIM_H
#define XFOIL_C_THREADS_SHIM_H

#if defined(__APPLE__)
#include <pthread.h>

typedef pthread_once_t once_flag;
#define ONCE_FLAG_INIT PTHREAD_ONCE_INIT

static inline void call_once(once_flag *flag, void (*func)(void))
{
    (void)pthread_once(flag, func);
}
#else
/* GCC and Clang: continue searching for the system C11 header. */
#include_next <threads.h>
#endif

#endif
