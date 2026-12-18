/* This file is part of Kaiju, Copyright 2015,2016 Peter Menzel and Anders Krogh,
 * Kaiju is licensed under the GPLv3, see the file LICENSE. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <pthread.h>
#include <fcntl.h>
#include <unistd.h>
#include <stdint.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <errno.h>

#include "common.h"
#include "bwt.h"
#include "fmi.h"
#include "suffixArray.h"



/***********************************************************************
 *
 * The BWT struct collects everything and points to both the suffix array
 * and the FMI
 *
 ***********************************************************************/





/***********************************************
 *
 * I/O stuff
 *
 ***********************************************/





/*
	 Write BWT header
	 */
void write_BWT_header(BWT *b, FILE *bwtfile) {
	fwrite(&(b->len),sizeof(IndexType),1,bwtfile);
	fwrite(&(b->nseq),sizeof(int),1,bwtfile);
	fwrite(&(b->alen),sizeof(int),1,bwtfile);
	fwrite(b->alphabet,sizeof(char),b->alen,bwtfile);
}


/*
	 Read BWT from file (made by mkbwt) and resturn in BWT struct
	 */
static int alphabet_ok(const char *a, int alen) {
	int i;
	for (i=0; i<alen; ++i) {
		if ((unsigned char)a[i] < 32 || (unsigned char)a[i] > 126) return 0;
	}
	return 1;
}

static BWT *read_BWT_header(FILE *bwtfile) {
	BWT *b=(BWT *)calloc(1,sizeof(BWT));

	if (fread(&(b->len),sizeof(IndexType),1,bwtfile)!=1) goto fail;
	if (fread(&(b->nseq),sizeof(int),1,bwtfile)!=1) goto fail;
	if (fread(&(b->alen),sizeof(int),1,bwtfile)!=1) goto fail;
	if (b->len < 0 || b->nseq < 0 || b->alen < 1 || b->alen > 4096) goto fail;
	b->alphabet=(char *)calloc(sizeof(char),b->alen+1);
	if (fread(b->alphabet,sizeof(char),b->alen,bwtfile)!=(size_t)b->alen) goto fail;
	if (!alphabet_ok(b->alphabet,b->alen)) goto fail;

	return b;

fail:
	fprintf(stderr,"Error: BWT header is truncated or corrupt\n");
	exit(EXIT_FAILURE);
}


/*
	 Read BWT from file (made by mkbwt) and return in BWT struct
	 */
BWT *read_BWT(FILE *bwtfile) {
	BWT *b=read_BWT_header(bwtfile);
	b->bwt = (uchar *)malloc((size_t)b->len*sizeof(uchar));
	if (!b->bwt) { fprintf(stderr,"Error: out of memory reading BWT\n"); exit(EXIT_FAILURE); }
	if (fread(b->bwt,sizeof(uchar),b->len,bwtfile)!=(size_t)b->len) {
		fprintf(stderr,"Error: BWT is truncated or corrupt\n");
		exit(EXIT_FAILURE);
	}
	return b;
}


/*
	 Read indexes from one file (made by mkfmi) and resturn in BWT struct
	 */
BWT *readIndexes(FILE *fp) {
	BWT *b=read_BWT_header(fp);

	b->bwt=NULL;

	b->s = read_suffixArray_header(fp);   /* exits on error */
	read_suffixArray_body(b->s, fp);      /* exits on error */
	b->f = read_fmi(fp);
	if (!b->f) { free_suffixArray(b->s); free(b->alphabet); free(b); return NULL; }

	/* The BWT length is stored in all three sections; they must agree */
	if (b->s->len != b->len || b->f->bwtlen != b->len) {
		fprintf(stderr, "Error: inconsistent BWT length between the BWT, suffix array and FM-index sections\n");
		free_suffixArray(b->s); free(b->alphabet); free(b->f->bwt); free(b->f->index1); free(b->f->index2); free(b->f->startLcode); free(b->f); free(b);
		return NULL;
	}

	/* The file must be consumed exactly: no missing or trailing bytes */
	{
		struct stat st;
		off_t pos = ftello(fp);
		if (fstat(fileno(fp), &st) != 0 || pos < 0 || (uintmax_t)st.st_size != (uintmax_t)pos) {
			fprintf(stderr, "Error: file size does not match the index contents\n");
			free_suffixArray(b->s); free(b->alphabet); free(b->f->bwt); free(b->f->index1); free(b->f->index2); free(b->f->startLcode); free(b->f); free(b);
			return NULL;
		}
	}

	return b;
}

/*
 	 Read indexes from a memory-mapped file and return in a BWT struct.
 	 The bulk of the data (BWT string, FM-index checkpoints, suffix array
 	 checkpoints) is used in-place in the mapping, so multiple processes
 	 sharing the file share these physical pages. The per-sequence id strings
 	 are referenced through offsets into the mapping as well.
 	 Exits the program on any error (like the other loader paths).
 */
BWT *readIndexes_mmap(const char *path) {
	int fd = open(path, O_RDONLY);
	if (fd < 0) { fprintf(stderr, "Error: cannot open file %s: %s\n", path, strerror(errno)); exit(EXIT_FAILURE); }
	struct stat st;
	if (fstat(fd, &st) != 0) { fprintf(stderr, "Error: cannot stat file %s: %s\n", path, strerror(errno)); close(fd); exit(EXIT_FAILURE); }
	size_t map_size = (size_t)st.st_size;
	if (map_size == 0) { fprintf(stderr, "Error: file %s is empty\n", path); close(fd); exit(EXIT_FAILURE); }

	/* Read-only shared mapping: all processes mapping this file share the same physical pages.
	 * Populate the mapping up-front (like the fread path bulk-loads the index): it reads the
	 * file with the kernel's sequential reader instead of faulting every page in at random
	 * access time during classification, which would be much slower on huge indexes.
	 * The pages are still shared, not copied — only the population strategy changes. */
	void *base = NULL;
#ifdef MAP_POPULATE
	base = mmap(NULL, map_size, PROT_READ, MAP_SHARED | MAP_POPULATE, fd, 0);
	if (base == MAP_FAILED) {
		int e = errno;
		fprintf(stderr, "Warning: MAP_POPULATE failed (%s); falling back to lazy loading\n", strerror(e));
		base = NULL;
		errno = 0;
	}
#endif
	if (base == NULL) {
		base = mmap(NULL, map_size, PROT_READ, MAP_SHARED, fd, 0);
		int saved_errno = errno;
		if (base == MAP_FAILED) { fprintf(stderr, "Error: cannot mmap file %s: %s\n", path, strerror(saved_errno)); exit(EXIT_FAILURE); }
		/* lazy path: tell the kernel to not bother with readahead for a random-access workload */
#ifdef MADV_RANDOM
		madvise(base, map_size, MADV_RANDOM); /* best effort, ignore errors */
#endif
	}
	/* Ask for huge pages if the kernel/THP setup allows (ignored otherwise).
	   The index is accessed randomly, so 2 MiB pages cut TLB misses. */
#ifdef MADV_HUGEPAGE
	madvise(base, map_size, MADV_HUGEPAGE); /* best effort, ignore errors */
#endif
	close(fd);

	MapCursor cur;
	cur.base = (const unsigned char *)base;
	cur.off = 0;
	cur.size = map_size;

	BWT *b = (BWT *)calloc(1,sizeof(BWT));

	/* Part 1: BWT header */
	if (map_read(&b->len, &cur, sizeof(IndexType))) goto corrupt;
	if (map_read(&b->nseq, &cur, sizeof(int))) goto corrupt;
	if (map_read(&b->alen, &cur, sizeof(int))) goto corrupt;
	if (b->len < 0 || b->nseq < 0 || b->alen < 1 || b->alen > 4096) goto corrupt;
	b->alphabet = (char *)calloc((size_t)b->alen+1, 1);
	if (!b->alphabet) goto corrupt;
	if (map_read(b->alphabet, &cur, b->alen)) goto corrupt;
	if (!alphabet_ok(b->alphabet, b->alen)) goto corrupt;
	b->bwt = NULL; /* the actual BWT lives in b->f->bwt */

	/* Part 2: suffix array (header, ids, checkpoints) */
	b->s = read_suffixArray_mmap(&cur);
	if (!b->s) goto corrupt;

	/* Part 3: FM index */
	b->f = read_fmi_mmap(&cur);
	if (!b->f) goto corrupt;

	/* The BWT length is stored in all three sections; they must agree */
	if (b->s->len != b->len || b->f->bwtlen != b->len) goto corrupt;

	if (cur.off != map_size) goto corrupt;   /* trailing bytes: not a valid kaiju index */
	return b;

corrupt:
	fprintf(stderr, "Error: file %s is truncated or corrupt\n", path);
	exit(EXIT_FAILURE);
}





/***********************************************
 *
 * Query SA && FMI
 *
 ***********************************************/



/* Find suffix for suffix number i
	 Return sequence number in *iseq and position in *pos
	 */
void get_suffix(FMI *fmi, suffixArray *s, IndexType i, int *iseq, IndexType *pos) {
	IndexType k=0;
	uchar c=1;
	IndexType idx;

	if (i < 0 || i > fmi->bwtlen) {
		fprintf(stderr, "Error: suffix-array index out of range (the .fmi file is corrupt?)\n");
		exit(EXIT_FAILURE);
	}

	while ( c && (i & s->check) ) {
		i = FMindexCurrent(fmi,&c,i);
		++k;
	}

	if (c) {
		idx = (i>>s->chpt_exp)-((s->nseq-1)>>s->chpt_exp)-1;
		if (idx < 0 || idx >= s->ncheck) {
			fprintf(stderr, "Error: suffix-array checkpoint index out of range (the .fmi file is corrupt?)\n");
			exit(EXIT_FAILURE);
		}
		suffixArray_decode_number(iseq, pos, idx, s);
		if (*iseq < 0 || *iseq >= s->nseq) {
			fprintf(stderr, "Error: sequence index out of range (the .fmi file is corrupt?)\n");
			exit(EXIT_FAILURE);
		}
		*pos += k;
	}
	else { *iseq = (int)i; *pos=k-1; }

}


/*
	 Reconstruct sequence number snum (according to the original order of the sequence file)
	 */
uchar *retrieve_seq(int snum, BWT *b) {
	IndexType l, k;
	uchar *seq, *cur;

	if (snum < 0 || snum >= b->s->nseq) {
		fprintf(stderr, "Error: sequence number out of range (the .fmi file is corrupt?)\n");
		exit(EXIT_FAILURE);
	}

	l = b->s->seqlengths[snum];
	k = (IndexType)(b->s->seqTermOrder[snum]);
	seq = (uchar *)malloc((l+2)*sizeof(uchar));

	cur = seq+l+1;
	*cur-- = 0; *cur-- = 0;
	while (cur>=seq) {
		k = FMindexCurrent(b->f, cur, k);
		--cur;
	}
	return seq;
}


/* Find whole (initial) suffix interval for letter ct */
IndexType InitialSI(FMI *f, uchar ct, IndexType *si) {
	IndexType r = f->N1-1;
	si[0]=fmi_index1(f,r,ct);
	if (ct<f->alen-1) si[1]=fmi_index1(f,r,ct+1);
	else si[1]=f->bwtlen;
	return si[1]-si[0]+1;
}



/* Finds the suffix interval for letter ct
	 If newsi==NULL and an SI is found, it OVERWRITES values in si
	 Note that the actual SI is from si[0] to si[1]-1
	 */
IndexType UpdateSI(FMI *f, uchar ct, IndexType *si, IndexType *newsi) {
	IndexType nsi[2];

	nsi[0] = FMindex(f, ct, si[0]);
	nsi[1] = FMindex(f, ct, si[1]);

	if (nsi[0]>=nsi[1]) return 0;

	if (!newsi) newsi=si;
	newsi[0] = nsi[0];
	newsi[1] = nsi[1];

	return nsi[1] - nsi[0];
}




static SI *alloc_SI(IndexType *si, int query_pos, int query_len){
	SI *r = (SI *)malloc(sizeof(SI));
	r->start = si[0];
	r->len=(int)(si[1]-si[0]);
	r->qi = query_pos;
	r->ql = query_len;
	r->count = 0;
	r->next = NULL;
	r->samelen = NULL;
	return r;
}



void recursive_free_SI(SI *si) {
	if (!si) return;
	if (si->next) recursive_free_SI(si->next);
	if (si->samelen) recursive_free_SI(si->samelen);
	free(si);
}


/*
	 Free matches of each length until there are at least max (we would get <max
	 if more were freed).
	 Returns min length of retained matches
	 */
static inline int free_until_max_SI(SI *si, int max) {
	int n;
	SI *cur;
	if (!si || si->count<=max ) return 0;
	n = si->count;
	cur = si;
	while (cur->next && n - cur->next->count < max) cur=cur->next;
	// Now cur->next==NULL OR totalcount>=max for cur
	if (cur->next) {
		n = cur->next->count;
		recursive_free_SI(cur->next);
		cur->next=NULL;
		while (si) {si->count -= n; si=si->next; }
	}
	return cur->ql;
}



// Brute force stupid sorting (assuming short lists)
static SI *insert_SI_sorted(SI *base, SI *new) {
	SI *tmp;
	new->count=new->len;               // ->len is the si length = number of matches
	if (base==NULL) { return new; }
	if (base->ql<new->ql) {
		new->next=base;
		new->count += base->count;
		return new;
	}
	tmp=base;
	while (tmp->next && tmp->next->ql >= new->ql) {
		tmp->count += new->len;
		tmp=tmp->next;
	}
	tmp->count +=new->len;
	// Now tmp is >= new AND (tmp->next<new OR tmp->next==NULL)
	if (tmp->ql==new->ql) {
		new->samelen=tmp->samelen;
		if (tmp->samelen) new->count += tmp->samelen->count;
		tmp->samelen=new;
	}
	else {
		new->next=tmp->next;
		if (tmp->next) new->count += tmp->next->count;
		tmp->next=new;
	}
	return base;
}




/* Find maximal matches of str of length L in a sorted linked list
	 Returns null if there are no matchesBWT *b
	 If max_matches==0, not limit imposed
	 */
SI *maxMatches(FMI *f, char *str, int len, int L, int max_matches) {
	SI *first=NULL, *cur=NULL;
	IndexType si[2], l;
	int i, j, k;

	// Go through the sequence from the back
	for (j=len-1; j>=L-1; --j) {
		i=j;
		InitialSI(f, str[i], si);
		// Extend backward
		while ( i-- > 0 ) {
			if ( UpdateSI(f, str[i], si, NULL) == 0) break;
		}
		i+=1;
		l = j-i+1;
		if (l>=L) {
			// If the begin of the match (i) equals the the previous, it is within previous match
			if ( !cur || i < cur->qi ) {
				// fprintf(stderr,"MATCH %d %d-%d %ld\n",(int)(si[1]-si[0]), i,j, l);
				cur = alloc_SI(si, i, l);
				first = insert_SI_sorted(first, cur);
				// If max_matches is set, check to see if max is reached and reset L
				if (max_matches>0) {
					k = free_until_max_SI(first, max_matches);
					if (k>L) L=k;
					// The latest si may be freed if too short - then set it to NULL
					if (l<k) cur=NULL;
				}
			}
		}
		// If the last match reached beginning of sequence, no need to continue                                                                                                                                    
		if (i<=1) break;   
	}

	return first;
}

SI *maxMatches_withStart(FMI *f, char *str, int len, int L, int max_matches, IndexType si0, IndexType si1, int offset) {
	SI *first=NULL, *cur=NULL;
	IndexType si[2], l;
	int i, j, k;
	si[0] = si0;
	si[1] = si1;

	// Go through the sequence from the back
	j=len-1;
	//for (j=len-1; j>=L-1; --j) {
	i=j-offset+1;
	//InitialSI(f, str[i], si);
	// Extend backward
	while ( i-- > 0 ) {
		if ( UpdateSI(f, str[i], si, NULL) == 0) break;
	}
	i+=1;
	l = j-i+1;
	if (l>=L) {
		// If the begin of the match (i) equals the the previous, it is within previous match
	//	if ( !cur || i < cur->qi ) { // cur is never != NULL here
			//cur = alloc_SI(si, i, l);
			first = alloc_SI(si, i, l);
			//first = insert_SI_sorted(first, cur);
			// If max_matches is set, check to see if max is reached and reset L
			//if (max_matches>0) { this function is always called with max_matches=1, so save the if
			//	k = free_until_max_SI(first, max_matches);
			//	if (k>L) L=k;
				// The latest si may be freed if too short - then set it =NULL
			//	if (l<k) cur=NULL;
			//}
	//	}
	}
	// If the last match reached beginning of sequence, no need to continue
	//if (i<=1) break;
	//}

	return first;
}



/* Find maximal matches (longer than L) of str of length len in a linked list.
	 Returns all matches of maximal length.
	 Returns null if there are no matches

	 if jump is positive, it jumps by L-jump after having a match of length L
	 Note that L is dynamic (max length found)
	 */
SI *greedyExact(FMI *f, char *str, int len, int L, int jump) {
	SI *tmp, *first=NULL, *cur=NULL;
	IndexType si[2], l;
	int i, j, delta=1;

	if (jump>=0) delta=L-jump;

	// Go through the sequence from the back
	for (j=len-1; j>=L-1; j-=delta) {
		i=j;
		InitialSI(f, str[i], si);
		// Extend backward
		while ( i-- > 0 ) {
			if ( UpdateSI(f, str[i], si, NULL) == 0) break;
		}
		i+=1; // Start of match
		l = j-i+1;

		if (l>=L) {
			if (l>L) {
				recursive_free_SI(first);  // Free the shorter ones
				first = NULL;
				L=l;
				if (jump>=0) delta=L-jump;
			}
			cur = first;
			first = alloc_SI(si, i, l);
			first->samelen=cur;
		}
		if (i<=1) break;
	}

	return first;
}



