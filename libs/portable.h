/* portable.h - operating system independent helpers for stem3 (C++17) */
#ifndef QSTEM_PORTABLE_H
#define QSTEM_PORTABLE_H

#ifdef _OPENMP
#include <omp.h>
#else
inline int omp_get_max_threads() { return 1; }
inline int omp_get_thread_num() { return 0; }
inline int omp_get_num_threads() { return 1; }
inline void omp_set_dynamic(int) {}
inline void omp_set_num_threads(int) {}
#endif

/* create a folder (and its parents); returns 1 if it exists afterwards */
int qstem_mkdir(const char *path);
/* move (rename) a file, replacing the target */
int qstem_move(const char *from, const char *to);
/* delete a file if it exists */
int qstem_remove(const char *path);
/* copy a file into a folder */
int qstem_copy_to_folder(const char *file, const char *folder);
/* print the current date and time */
void qstem_print_date();
/* wall clock time in seconds */
double qstem_walltime();

#endif
