/* This file is part of Kaiju, Copyright 2015,2016 Peter Menzel and Anders Krogh,
 * Kaiju is licensed under the GPLv3, see the file LICENSE. */
#ifndef COMMON_h
#define COMMON_h

#include <stdio.h>

#include <string.h>

typedef unsigned char uchar;
typedef unsigned short int ushort;
typedef unsigned int uint;
typedef long int IndexType;

/* Cursor used to walk a memory-mapped file while bounds-checking every read.
 * All scalar reads use memcpy, so alignment in the mapped file does not
 * matter. Returns NULL (and leaves the cursor at the end) on overflow. */
typedef struct {
  const unsigned char *base;
  size_t off;
  size_t size;
} MapCursor;

static inline const unsigned char *map_take(MapCursor *c, size_t n) {
  if (c->off + n > c->size || c->off + n < c->off) return NULL;
  const unsigned char *p = c->base + c->off;
  c->off += n;
  return p;
}

static inline int map_read(void *dst, MapCursor *c, size_t n) {
  const unsigned char *p = map_take(c, n);
  if (!p) return -1;
  memcpy(dst, p, n);
  return 0;
}

static void ERROR(char *text, int errornum) {
  fprintf(stderr,"%s\n",text);
  exit(errornum);
}

static void ERRORs(char *format, char *text, int errornum) {
  fprintf(stderr,"%s\n",text);
  exit(errornum);
}


#endif
