/* This file is part of Kaiju, Copyright 2015,2016 Peter Menzel and Anders Krogh,
 * Kaiju is licensed under the GPLv3, see the file LICENSE. */
/**********************************************************************

   Functions for check-pointed suffix array


 **********************************************************************/



#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <unistd.h>
#include <time.h>

#include "sequence.h"
// #include "bwt.h"
#include "suffixArray.h"



/***********************************************
 *
 * Bit magic
 *
 ***********************************************/



static inline void suffixArray_set_masks(suffixArray *s) {
  s->mask = (1<<(s->pbits))-1;
  s->check = (1<<(s->chpt_exp))-1;
}


/* Encode long in n bytes (assumes that number can fit in n bytes) */
static inline void long2uchar(long k, uchar *c, int n) {
  while ( n-- >0 ) { c[n] = k; k = k>>8; }
}



/*
  Encode seq no. (nseq) and position (pos) in nbytes bytes in *code
*/
static inline void suffixArray_encode_number(int nseq, long pos, uchar *code, suffixArray *s) {
  long val = nseq;
  val = (val << s->pbits)  + pos;
  long2uchar(val, code, s->nbytes);
}



/* Returns the bits needed to encode a number (without using log2) */
static int bitsNeeded(long k) { int i=0; while (k>>i) ++i; return i; }




/***********************************************
 *
 * Sequence look-up
 *
 * Used only during construction of SA
 *
 ***********************************************/



/*
  To get from a position in the concatenated sequence to an actual sequence
  a hashing scheme is introduced. For every Hstep there is a
  pointer to the SEQstruct.
*/
void suffixArray_make_hash(SEQstruct *base, suffixArray *s, int Hstep) {
  SEQstruct *ss, **spt;
  long i, limit;

  s->hash_step = Hstep;
  // The number of entries in hash table
  i = 2+base->len/s->hash_step;
  // alloc table
  spt = s->hash = (SEQstruct **)malloc(i*sizeof(SEQstruct *));
  s->seqstart = base->start;

  ss=base;
  i=0;
  // Walk through all sequences
  while (ss->next) {
    ss = ss->next;
    limit = (long)(ss->start - s->seqstart) + ss->len;
    while (i*s->hash_step <= limit) spt[i++] = ss;
  }
}



/*
  Get pointer to sequence for a given position in concatenated string.
*/
static SEQstruct *hash_lookupSeq(char *suffix, suffixArray *s) {
  int i;
  //long pos = (long)(suffix - s->seqstart);
  SEQstruct *ss;

  //i = pos/s->hash_step;
  i = (long)(suffix - s->seqstart)/s->hash_step;
  ss = s->hash[i];
  // while ( pos > ss->pos + ss->len ) ss=ss->next;
  while ( suffix > ss->start + ss->len ) ss=ss->next;
  return ss;
}





/***********************************************
 *
 * Build SA, output SA
 *
 ***********************************************/






/* Allocate and initialize suffix array structure to hold SA checkpoint values
   Does NOT allocate space for array (->sa, ->ids, etc)
*/
suffixArray *init_suffixArray(SEQstruct *ss, int chpt_exp) {
  IndexType bwtlen, maxseqlen;
  int nseq;
  SEQstruct *cur;
  suffixArray *s = (suffixArray *)malloc(sizeof(suffixArray));

  /* Calculate the real length of the BWT and find max sequence length */
  cur = ss->next;
  bwtlen=nseq=0;
  maxseqlen=0;
  while (cur) {
    bwtlen += cur->len+1;
    if (cur->len>maxseqlen) maxseqlen=cur->len;
    ++nseq;
    cur = cur->next;
  }

  // fprintf(stderr,"bwtlen %ld nseq %d\n",bwtlen,nseq);

  s->len = bwtlen;
  s->nseq = nseq;
  s->chpt_exp = chpt_exp;
  s->maxlength = maxseqlen;
  s->hash_step = 0;

  s->ncheck = (s->len>>chpt_exp) - (s->nseq>>chpt_exp);
  s->sbits = bitsNeeded(s->nseq);
  s->pbits = bitsNeeded(s->maxlength);
  s->nbytes = (7+s->sbits+s->pbits)/8;
  suffixArray_set_masks(s);

  // s->sa = (uchar*)malloc(s->ncheck*s->nbytes*sizeof(uchar));
  // s->seq = (int*)malloc(s->nseq*sizeof(int));

  // Make seq hash. For step length use (arbitrarily) half the av. seq length
  suffixArray_make_hash(ss, s, (int)(0.5*bwtlen/nseq));

  s->sa=NULL;
  s->seqTermOrder=NULL;
  s->seqlengths=NULL;
  s->ids=NULL;
  s->ids_blob=NULL;
  s->ids_off=NULL;
  s->ids_blob_len=0;

  return s;
}




static void writeseq(char *s, int l, char *term, FILE *fp) {
  int i, n=0;
  char *a = "*ACDEFGHIKLMNPQRSTVWYX";
  for (i=0; i<l; ++i) {
    if (n || s[i]==0) { n=1; fprintf(fp,"%c",a[0]); }
    else fprintf(fp,"%c",a[s[i]]);
  }
  if (term) fprintf(fp,"%s",term);
}


/* Go through a suffix array and look up SA checkpoints, and write in files
 */
void write_suffixArray_checkpoints(char **sa, IndexType start, IndexType length,
				   suffixArray *s, FILE *sa_file) {
  IndexType i, k;
  uchar code[32];
  SEQstruct *seq;

  //  fprintf(stderr,"chkpt start=%ld end=%ld\n",start,start+length);


  /* NB: The suffixes being sorted do not include sequence ends (0), so
     the actual start is start+nseq
  */
  k = start + s->nseq;
  // k = start;

  for (i=0; i<length; ++i, ++k) {
    if ( !(k&s->check) ) {
      // Use position in long concatenated sequence
      seq=hash_lookupSeq(sa[i], s);
      suffixArray_encode_number(seq->sort_order,(long)(sa[i]-seq->start), code, s);
      fwrite(code,1,s->nbytes,sa_file);
      --(s->ncheck);

      /*
      if ( seq->start > sa[i] || seq->start+seq->len<sa[i]) {
	fprintf(stderr,"ERROR: k=%ld pos=%ld start=%ld len=%ld iseq=%d id=%s\n",
		k,(long)(sa[i]-seq->start),seq->pos,seq->len,seq->sort_order,seq->id);
      }
      */
    }
  }
}




/* Assumes that length of string is <256 - otherwise truncate */
static inline void writeString(char *str, FILE *fp) {
  uchar ul;
  int l;
  l = strlen(str);
  if (l>255) l=255;
  ul = l;
  fwrite(&ul,sizeof(uchar),1,fp);
  fwrite(str,sizeof(char),l,fp);
}



static inline char *readString(FILE *fp) {
  uchar ul;
  int l;
  char *str;
  if (fread(&ul,sizeof(uchar),1,fp)!=1) goto fail;
  l = ul;
  str = malloc((l+1)*sizeof(char));
  if (!str) goto fail;
  if (fread(str,sizeof(char),l,fp)!=(size_t)l) { free(str); goto fail; }
  str[l]='\0';
  return str;
fail:
  fprintf(stderr,"Error: suffix array file is truncated or corrupt\n");
  exit(EXIT_FAILURE);
}





/* Write SA header */
void write_suffixArray_header(suffixArray *s, FILE *fp) {
  int i;
  fwrite(&(s->len),sizeof(IndexType),1,fp);
  fwrite(&(s->ncheck),sizeof(IndexType),1,fp);
  fwrite(&(s->chpt_exp),sizeof(int),1,fp);
  fwrite(&(s->nbytes),sizeof(int),1,fp);
  fwrite(&(s->sbits),sizeof(int),1,fp);
  fwrite(&(s->pbits),sizeof(int),1,fp);
  fwrite(&(s->mask),sizeof(long),1,fp);
  fwrite(&(s->check),sizeof(long),1,fp);

  fwrite(&(s->nseq),sizeof(int),1,fp);
  for (i=0; i<s->nseq;++i) writeString(s->ids[i], fp);
  fwrite(s->seqTermOrder,sizeof(int),s->nseq,fp);  
  fwrite(s->seqlengths,sizeof(IndexType),s->nseq,fp);
  // fwrite(&(s->maxlength),sizeof(IndexType),1,fp);
}



/* Read SA. Exits the program on any error (like the other loader paths). */
suffixArray *read_suffixArray_header(FILE *fp) {
  int i;
  suffixArray *s = (suffixArray*)calloc(1,sizeof(suffixArray));

  #define SA_READ(dst, sz) \
    if (fread((dst),(sz),1,fp)!=1) goto fail;
  SA_READ(&s->len, sizeof(IndexType));
  SA_READ(&s->ncheck, sizeof(IndexType));
  SA_READ(&s->chpt_exp, sizeof(int));
  SA_READ(&s->nbytes, sizeof(int));
  SA_READ(&s->sbits, sizeof(int));
  SA_READ(&s->pbits, sizeof(int));
  SA_READ(&s->mask, sizeof(long));
  SA_READ(&s->check, sizeof(long));
  SA_READ(&s->nseq, sizeof(int));
  #undef SA_READ

  if (s->len < 0 || s->ncheck < 0 || s->nseq < 0) goto fail;
  if (s->chpt_exp < 0 || s->chpt_exp > 30) goto fail;
  if (s->nbytes < 1 || s->nbytes > 16) goto fail;
  if (s->sbits < 0 || s->sbits > 63) goto fail;
  if (s->pbits < 0 || s->pbits > 63) goto fail;

  s->ids = (char **)malloc((size_t)s->nseq*sizeof(char*));
  if (!s->ids && s->nseq > 0) goto fail;
  for (i=0; i<s->nseq;++i) s->ids[i] = readString(fp);
  s->seqTermOrder = (int *)malloc((size_t)s->nseq*sizeof(int));
  if (!s->seqTermOrder && s->nseq > 0) goto fail;
  if (fread(s->seqTermOrder,sizeof(int),s->nseq,fp)!=(size_t)s->nseq) goto fail;
  s->seqlengths = (IndexType *)malloc((size_t)s->nseq*sizeof(IndexType));
  if (!s->seqlengths && s->nseq > 0) goto fail;
  if (fread(s->seqlengths,sizeof(IndexType),s->nseq,fp)!=(size_t)s->nseq) goto fail;

  s->sa = NULL;
  s->maxlength=0;
  s->hash=NULL;
  s->hash_step=0;
  s->ids_blob=NULL;
  s->ids_off=NULL;
  s->ids_blob_len=0;

  return s;

fail:
  free_suffixArray(s);
  fprintf(stderr, "Error: suffix array file is truncated or corrupt\n");
  exit(EXIT_FAILURE);
}

/* Free the parts of a suffixArray that are heap-allocated.
   Note: in mmap mode, s->sa and s->ids_blob point into the mapping and are
   NOT freed. */
void free_suffixArray(suffixArray *s) {
  int i;
  if (!s) return;
  if (s->ids) {
    for (i=0; i<s->nseq; ++i) free(s->ids[i]);
    free(s->ids);
  }
  free(s->seqTermOrder);
  free(s->seqlengths);
  if (s->ids_blob == NULL) free(s->sa);  /* sa only malloc'd in classic mode */
  free(s->ids_off);
  free(s);
}

/* Sanity limits for the numbers in the file, so a corrupt file cannot
   trigger an absurd allocation. chpt_exp is ~5 for real databases. */
#define SA_MAX_CHPT_EXP 30
#define SA_MAX_NBITS    63

/* Read the suffix array section (and the ids blob preceding the SA
   checkpoints) out of a memory-mapped file. The checkpoint blob and the
   id strings are used in-place in the mapping; only small per-sequence
   arrays (seqTermOrder, seqlengths, ids offsets) are copied. */
suffixArray *read_suffixArray_mmap(MapCursor *cur) {
  int i;
  suffixArray *s = (suffixArray *)calloc(1,sizeof(suffixArray));

  if (map_read(&s->len,cur,sizeof(IndexType))) goto fail;
  if (map_read(&s->ncheck,cur,sizeof(IndexType))) goto fail;
  if (map_read(&s->chpt_exp,cur,sizeof(int))) goto fail;
  if (map_read(&s->nbytes,cur,sizeof(int))) goto fail;
  if (map_read(&s->sbits,cur,sizeof(int))) goto fail;
  if (map_read(&s->pbits,cur,sizeof(int))) goto fail;
  if (map_read(&s->mask,cur,sizeof(long))) goto fail;
  if (map_read(&s->check,cur,sizeof(long))) goto fail;
  if (map_read(&s->nseq,cur,sizeof(int))) goto fail;

  /* Sanity-check the values before allocating anything derived from them */
  if (s->len < 0 || s->ncheck < 0 || s->nseq < 0) goto fail;
  if (s->chpt_exp < 0 || s->chpt_exp > SA_MAX_CHPT_EXP) goto fail;
  if (s->nbytes < 1 || s->nbytes > 16) goto fail;
  if (s->sbits < 0 || s->sbits > SA_MAX_NBITS) goto fail;
  if (s->pbits < 0 || s->pbits > SA_MAX_NBITS) goto fail;
  /* every sequence needs at least 1 byte for its id in the blob */
  if ((size_t)s->nseq > cur->size - cur->off) goto fail;

  /* ids blob: sequence of [1-byte length][length bytes], not NUL-terminated */
  {
    size_t ids_start = cur->off;
    size_t off = ids_start;
    s->ids_off = (size_t *)malloc((size_t)s->nseq*sizeof(size_t));
    if (!s->ids_off && s->nseq > 0) goto fail;
    for (i=0; i<s->nseq; ++i) {
      unsigned char l;
      if (off >= cur->size) goto fail;
      l = cur->base[off];
      if (off + 1 + (size_t)l > cur->size) goto fail;
      s->ids_off[i] = off - ids_start;  /* offset relative to blob start */
      off += 1 + (size_t)l;
    }
    cur->off = off;
    s->ids_blob = cur->base + ids_start;
    s->ids_blob_len = off - ids_start;
    s->ids = NULL;
  }

  {
    const unsigned char *p = map_take(cur, (size_t)s->nseq*sizeof(int));
    if (!p) goto fail;
    s->seqTermOrder = (int *)malloc((size_t)s->nseq*sizeof(int));
    if (!s->seqTermOrder && s->nseq > 0) goto fail;
    memcpy(s->seqTermOrder, p, (size_t)s->nseq*sizeof(int));
  }
  {
    const unsigned char *p = map_take(cur, (size_t)s->nseq*sizeof(IndexType));
    if (!p) goto fail;
    s->seqlengths = (IndexType *)malloc((size_t)s->nseq*sizeof(IndexType));
    if (!s->seqlengths && s->nseq > 0) goto fail;
    memcpy(s->seqlengths, p, (size_t)s->nseq*sizeof(IndexType));
  }

  /* SA checkpoint blob: used in-place in the mapping */
  s->sa = (uchar *)map_take(cur, (size_t)s->ncheck*(size_t)s->nbytes);
  if (!s->sa) goto fail;

  s->maxlength = 0;
  s->hash = NULL;
  s->hash_step = 0;

  return s;

fail:
  free_suffixArray(s);
  return NULL;
}




/* Read SA  */
void read_suffixArray_body(suffixArray *s, FILE *fp) {
  s->sa = (uchar *)malloc((size_t)s->ncheck*(size_t)s->nbytes);
  if (!s->sa) { fprintf(stderr,"Error: out of memory reading suffix array\n"); exit(EXIT_FAILURE); }
  if (fread(s->sa,sizeof(uchar),(size_t)s->ncheck*(size_t)s->nbytes,fp) != (size_t)s->ncheck*(size_t)s->nbytes) {
    fprintf(stderr,"Error: suffix array file is truncated or corrupt\n");
    exit(EXIT_FAILURE);
  }
}



void write_suffixArray(suffixArray *s, FILE *fp) {
  write_suffixArray_header(s,fp);
  fwrite(s->sa,sizeof(uchar),s->ncheck*s->nbytes,fp);
}

