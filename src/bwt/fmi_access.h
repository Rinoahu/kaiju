/* Byte-offset accessors for the flat FMI index arrays.
   The mmap'd index sections are not guaranteed to be aligned, so always go
   through these helpers (memcpy compiles to a single unaligned load/store
   on x86/ARM). Include this AFTER the FMI struct definition. */
#ifndef FMI_ACCESS_h
#define FMI_ACCESS_h

#include <string.h>

static inline IndexType fmi_index1(const FMI *f, size_t row, int c) {
  IndexType v; memcpy(&v, f->index1 + ((size_t)row*(size_t)f->alen + (size_t)c)*sizeof(IndexType), sizeof(v)); return v;
}
static inline void fmi_set_index1(FMI *f, size_t row, int c, IndexType v) {
  memcpy(f->index1 + ((size_t)row*(size_t)f->alen + (size_t)c)*sizeof(IndexType), &v, sizeof(v));
}
static inline ushort fmi_index2(const FMI *f, size_t row, int c) {
  ushort v; memcpy(&v, f->index2 + ((size_t)row*(size_t)f->alen + (size_t)c)*sizeof(ushort), sizeof(v)); return v;
}
static inline void fmi_set_index2(FMI *f, size_t row, int c, ushort v) {
  memcpy(f->index2 + ((size_t)row*(size_t)f->alen + (size_t)c)*sizeof(ushort), &v, sizeof(v));
}

#endif
