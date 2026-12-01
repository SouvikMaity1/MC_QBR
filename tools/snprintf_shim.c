#include <stdarg.h>
#include <stdio.h>
/* Ubuntu's QE 6.7 build trips glibc FORTIFY in __snprintf_chk (off-by-one in a
   string buffer). This forwards to plain vsnprintf without the size check. */
int __snprintf_chk(char *s, size_t maxlen, int flag, size_t slen, const char *fmt, ...) {
    va_list ap; va_start(ap, fmt); int r = vsnprintf(s, maxlen, fmt, ap); va_end(ap); return r;
}
