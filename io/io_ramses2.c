/* RAMSES2 / mini-ramses particle reader for Rockstar (FILE_FORMAT = "RAMSES2").
 * Classic RAMSES outputs (Fortran-record part_NNNNN.outXXXXX files) use a
 * different layout and are not read here.
 *
 * An output_NNNNN folder holds info.txt, part_header.txt and one or more
 * part.NNNNN files.  Each part file is flat binary:
 *   int32 ndim, int32 npart,
 *   then one contiguous array of npart values per field component,
 *   in the order listed under "Particle fields" in part_header.txt
 *   (e.g. pos f4 3, vel f4 3, mass f4 1, level i4 1, birth_id i4 1).
 * Because every column is contiguous, any particle range can be read
 * with a seek per column, which lets several readers share one file.
 *
 * FORCE_RES is set to the finest cell size, BOX_SIZE / 2^level, where level
 * is levelmax from info.txt, lowered at early times as RAMSES2 does when
 * the run's namelist.txt sets aexp_lock_refine > 0.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <sys/types.h>
#include <sys/stat.h>
#include "io_ramses2.h"
#include "io_util.h"
#include "../check_syscalls.h"
#include "../config_vars.h"
#include "../universal_constants.h"

/* Unit constants, matching astropy (used by the Python RAMSES tools). */
#define RAMSES_MPC_IN_CM 3.0856775814913673e24
#define RAMSES_MSUN_IN_G 1.988409870698051e33
#define RAMSES_KM_IN_CM  1e5

#define RAMSES_CHUNK (1<<22)   /* particles per read */
#define RAMSES_MAX_FIELDS 64
#define RAMSES_PATH_LEN 2048

/* snprintf into a path buffer, aborting if the path does not fit. */
#define RAMSES_PATH(buf, ...) do { \
    if (snprintf(buf, RAMSES_PATH_LEN, __VA_ARGS__) >= RAMSES_PATH_LEN) { \
      fprintf(stderr, "[Error] RAMSES2 path too long.\n"); exit(1); } \
  } while (0)

struct ramses_field {
  char name[64];
  char kind;            /* 'f' or 'i' */
  int64_t width;        /* bytes per value: 4 or 8 */
  int64_t ncomp;
  int64_t prefix_bytes; /* bytes per particle in all earlier fields */
};

struct ramses_info {
  int64_t nfile, ndim, levelmin, levelmax;
  double boxlen, aexp, H0, omega_m, omega_l, omega_b, unit_l, unit_d, unit_t;
};

struct ramses_header {
  int64_t total_particles, nfile, num_fields, bytes_per_particle;
  struct ramses_field fields[RAMSES_MAX_FIELDS];
};

static char *_ramses_trim(char *s) {
  char *e;
  while (*s==' ' || *s=='\t') s++;
  e = s + strlen(s);
  while (e>s && (e[-1]=='\n' || e[-1]=='\r' || e[-1]==' ' || e[-1]=='\t')) e--;
  *e = 0;
  return s;
}

static void ramses_read_info(char *dir, struct ramses_info *info) {
  char filename[RAMSES_PATH_LEN], buffer[1024], *eq, *key, *val;
  int64_t found = 0;
  FILE *input;
  RAMSES_PATH(filename, "%s/info.txt", dir);
  input = check_fopen(filename, "r");
  memset(info, 0, sizeof(struct ramses_info));
  while (fgets(buffer, 1024, input)) {
    if (!(eq = strchr(buffer, '='))) continue;
    *eq = 0;
    key = _ramses_trim(buffer);
    val = _ramses_trim(eq+1);
#define RAMSES_KEY(k, var, conv) \
    if (!strcmp(key, k)) { info->var = conv(val); found++; continue; }
    RAMSES_KEY("nfile", nfile, atoll);
    RAMSES_KEY("ndim", ndim, atoll);
    RAMSES_KEY("levelmin", levelmin, atoll);
    RAMSES_KEY("levelmax", levelmax, atoll);
    RAMSES_KEY("boxlen", boxlen, atof);
    RAMSES_KEY("aexp", aexp, atof);
    RAMSES_KEY("H0", H0, atof);
    RAMSES_KEY("omega_m", omega_m, atof);
    RAMSES_KEY("omega_l", omega_l, atof);
    RAMSES_KEY("omega_b", omega_b, atof);
    RAMSES_KEY("unit_l", unit_l, atof);
    RAMSES_KEY("unit_d", unit_d, atof);
    RAMSES_KEY("unit_t", unit_t, atof);
#undef RAMSES_KEY
  }
  fclose(input);
  if (found != 13) {
    fprintf(stderr, "[Error] Expected 13 known keys in %s; found %"PRId64".\n",
	    filename, found);
    exit(1);
  }
  if (info->ndim != 3) {
    fprintf(stderr, "[Error] %s has ndim = %"PRId64"; Rockstar needs 3.\n",
	    filename, info->ndim);
    exit(1);
  }
  if (info->levelmin < 1 || info->levelmax < info->levelmin) {
    fprintf(stderr, "[Error] %s has levelmin = %"PRId64" and levelmax = "
	    "%"PRId64".\n", filename, info->levelmin, info->levelmax);
    exit(1);
  }
}

/* Returns aexp_lock_refine from the namelist copy (namelist.txt) in an
   output folder, or -1 (RAMSES2's default: no lock) if it is not set.
   Only lines inside a namelist group (between "&NAME" and "/") are read;
   text after "!" is a comment and Fortran "d" exponents are accepted. */
static double ramses_read_aexp_lock(char *dir, int64_t verbose) {
  char filename[RAMSES_PATH_LEN], buffer[1024], *c, *k, *v, *end;
  const char *key = "aexp_lock_refine";
  int64_t in_group = 0, keylen = strlen(key);
  double value = -1;
  FILE *input;
  RAMSES_PATH(filename, "%s/namelist.txt", dir);
  if (!(input = fopen(filename, "r"))) {
    if (verbose)
      fprintf(stderr, "[Warning] No %s; assuming aexp_lock_refine is not "
	      "set when deriving FORCE_RES.\n", filename);
    return -1;
  }
  while (fgets(buffer, 1024, input)) {
    if ((c = strchr(buffer, '!'))) *c = 0;
    for (c = buffer; *c; c++) *c = tolower((unsigned char)*c);
    c = _ramses_trim(buffer);
    if (c[0] == '&') { in_group = 1; continue; }
    if (c[0] == '/') { in_group = 0; continue; }
    if (!in_group) continue;
    for (k = strstr(c, key); k; k = strstr(k+1, key)) {
      if (k > c && k[-1] != ' ' && k[-1] != '\t' && k[-1] != ',') continue;
      v = k + keylen;
      while (*v == ' ' || *v == '\t') v++;
      if (*v != '=') continue;
      v++;
      for (k = v; *k && *k != ','; k++) if (*k == 'd') *k = 'e';
      value = strtod(v, &end);
      if (end == v) {
	fprintf(stderr, "[Error] Cannot parse %s in %s.\n", key, filename);
	exit(1);
      }
      break;
    }
  }
  fclose(input);
  return value;
}

/* Finest AMR level allowed at this snapshot, as core_top_level() in
   RAMSES2's core/core_sf_support.f90 computes it.  mass_code is the
   particle mass in code units. */
static int64_t ramses_top_level(struct ramses_info *info, double aexp_lock,
				double mass_code, char *dir) {
  int64_t l, nlevelmax_part = -1, lock;
  double mm1;
  if (aexp_lock <= 0) return info->levelmax;
  /* nlevelmax_part, as in r_broadcast_mp_min() (pm/input_part.f90). */
  for (l=1; l<64; l++) {
    mm1 = pow(0.5, 3*l) * (1.0 - info->omega_b/info->omega_m);
    if (mm1 > 0.9*mass_code && mm1 < 1.1*mass_code) { nlevelmax_part = l; break; }
  }
  if (nlevelmax_part < 0) {
    fprintf(stderr, "[Error] With aexp_lock_refine set, RAMSES2 needs a "
	    "particle mass of 0.5^(3l)(1-omega_b/omega_m) for some level l, "
	    "but %s has %.9g (code units).\n", dir, mass_code);
    exit(1);
  }
  /* The cast truncates toward zero, like Fortran int(). */
  lock = info->levelmax
    + (int64_t)(log(info->aexp/aexp_lock/2.0)/log(2.0));
  if (lock < nlevelmax_part + 4) lock = nlevelmax_part + 4;
  return (lock < info->levelmax) ? lock : info->levelmax;
}

static void ramses_read_header(char *dir, struct ramses_header *h) {
  char filename[RAMSES_PATH_LEN], buffer[1024], *line, type[16];
  int64_t state = 0, bytes = 0, i;
  int ncomp;
  struct ramses_field *f;
  FILE *input;
  RAMSES_PATH(filename, "%s/part_header.txt", dir);
  input = check_fopen(filename, "r");
  memset(h, 0, sizeof(struct ramses_header));
  h->total_particles = h->nfile = -1;
  while (fgets(buffer, 1024, input)) {
    line = _ramses_trim(buffer);
    if (!strlen(line)) continue;
    if (!strcmp(line, "Total number of particles")) { state = 1; continue; }
    if (!strcmp(line, "Total number of files")) { state = 2; continue; }
    if (!strcmp(line, "Particle fields")) { state = 3; continue; }
    if (state == 1) { h->total_particles = atoll(line); state = 0; }
    else if (state == 2) { h->nfile = atoll(line); state = 0; }
    else if (state == 3) {
      if (h->num_fields >= RAMSES_MAX_FIELDS) {
	fprintf(stderr, "[Error] Too many particle fields in %s.\n", filename);
	exit(1);
      }
      f = h->fields + h->num_fields;
      if (sscanf(line, "%63s %15s %d", f->name, type, &ncomp) != 3 ||
	  (type[0] != 'f' && type[0] != 'i') ||
	  (strcmp(type+1, "4") && strcmp(type+1, "8")) || ncomp < 1) {
	fprintf(stderr, "[Error] Cannot parse particle field \"%s\" in %s.\n",
		line, filename);
	exit(1);
      }
      f->kind = type[0];
      f->width = atoi(type+1);
      f->ncomp = ncomp;
      f->prefix_bytes = bytes;
      bytes += f->width * f->ncomp;
      h->num_fields++;
    }
  }
  fclose(input);
  h->bytes_per_particle = bytes;
  if (h->total_particles < 0 || h->nfile < 1 || !h->num_fields) {
    fprintf(stderr, "[Error] Could not read particle count, file count and "
	    "fields from %s.\n", filename);
    exit(1);
  }
  for (i=0; i<h->num_fields; i++) {
    if (!strcmp(h->fields[i].name, "pos") || !strcmp(h->fields[i].name, "vel")) {
      if (h->fields[i].ncomp != 3 || h->fields[i].kind != 'f') {
	fprintf(stderr, "[Error] Field %s in %s must be 3 floats.\n",
		h->fields[i].name, filename);
	exit(1);
      }
    }
  }
}

static struct ramses_field *ramses_field(struct ramses_header *h, char *name,
					 char kind, char *dir) {
  int64_t i;
  for (i=0; i<h->num_fields; i++) {
    if (strcmp(h->fields[i].name, name)) continue;
    if (h->fields[i].kind != kind) {
      fprintf(stderr, "[Error] Field %s in %s/part_header.txt has the wrong type.\n",
	      name, dir);
      exit(1);
    }
    return h->fields + i;
  }
  fprintf(stderr, "[Error] No \"%s\" field in %s/part_header.txt.\n", name, dir);
  exit(1);
}

/* Opens a part file and checks its header and size. Returns its npart. */
static FILE *ramses_open_part(char *filename, struct ramses_header *h,
			      int64_t *npart) {
  int32_t head[2];
  off_t size, expected;
  FILE *input = check_fopen(filename, "rb");
  check_fread(head, sizeof(int32_t), 2, input);
  if (head[0] != 3 || head[1] < 0) {
    fprintf(stderr, "[Error] Unexpected header in %s (ndim = %d, npart = %d).\n",
	    filename, head[0], head[1]);
    exit(1);
  }
  *npart = head[1];
  check_fseeko(input, 0, SEEK_END);
  size = ftello(input);
  expected = 8 + (off_t)(*npart) * h->bytes_per_particle;
  if (size != expected) {
    fprintf(stderr, "[Error] %s is %"PRId64" bytes; part_header.txt fields "
	    "and npart = %"PRId64" give %"PRId64" bytes.\n", filename,
	    (int64_t)size, *npart, (int64_t)expected);
    exit(1);
  }
  return input;
}

/* Reads count values of one field component, starting at particle start of
   a part file with npart particles, into buffer (count*width bytes). */
static void ramses_read_column(FILE *input, int64_t npart, struct ramses_field *f,
			       int64_t comp, int64_t start, int64_t count,
			       void *buffer) {
  off_t offset = 8 + (off_t)npart*(f->prefix_bytes + comp*f->width)
    + (off_t)start*f->width;
  check_fseeko(input, offset, SEEK_SET);
  check_fread(buffer, f->width, count, input);
}

static inline double ramses_float(void *buffer, int64_t width, int64_t i) {
  if (width == 4) return (double)(((float *)buffer)[i]);
  return ((double *)buffer)[i];
}

static inline int64_t ramses_int(void *buffer, int64_t width, int64_t i) {
  if (width == 4) return (int64_t)(((int32_t *)buffer)[i]);
  return ((int64_t *)buffer)[i];
}

void load_particles_ramses2(char *filename, int64_t block, int64_t num_blocks,
			   struct particle **p, int64_t *num_p) {
  char dir[RAMSES_PATH_LEN], partname[RAMSES_PATH_LEN], *slash;
  struct stat st;
  struct ramses_info info;
  struct ramses_header h;
  struct ramses_field *fpos, *fvel, *fmass, *fid;
  int64_t j, k, ifile, nfiles, is_dir, npart, file_start, p_start, to_read;
  int64_t lo, hi, done, n, out, mass_found = 0, level;
  double pos_factor, vel_factor, mass_code = 0, m, x, aexp_lock, old_force_res;
  float xf;
  void *buffer = NULL;
  FILE *input;

  if (stat(filename, &st) != 0) {
    fprintf(stderr, "[Error] Cannot find RAMSES2 output %s.\n", filename);
    exit(1);
  }
  is_dir = S_ISDIR(st.st_mode);
  RAMSES_PATH(dir, "%s", filename);
  if (!is_dir) {
    slash = strrchr(dir, '/');
    if (slash) *slash = 0;
    else RAMSES_PATH(dir, ".");
  }

  ramses_read_info(dir, &info);
  ramses_read_header(dir, &h);
  if (h.nfile != info.nfile) {
    fprintf(stderr, "[Error] %s/info.txt has nfile = %"PRId64" but "
	    "part_header.txt has %"PRId64" files.\n", dir, info.nfile, h.nfile);
    exit(1);
  }
  fpos = ramses_field(&h, "pos", 'f', dir);
  fvel = ramses_field(&h, "vel", 'f', dir);
  fmass = ramses_field(&h, "mass", 'f', dir);
  fid = ramses_field(&h, "birth_id", 'i', dir);

  /* Cosmology and units.  unit_l is a proper length, so dividing by aexp
     gives comoving lengths.  unit_l/unit_t gives physical peculiar
     velocities. */
  SCALE_NOW = info.aexp;
  h0 = info.H0 / 100.0;
  Om = info.omega_m;
  Ol = info.omega_l;
  if (fabs(Om + Ol - 1.0) > 1e-3) {
    fprintf(stderr, "[Error] Rockstar needs a flat cosmology, but %s/info.txt "
	    "has omega_m + omega_l = %.17g.\n", dir, Om+Ol);
    exit(1);
  }
  if (fabs(Om + Ol - 1.0) > 1e-5 && block <= 0)
    fprintf(stderr, "[Warning] omega_m + omega_l - 1 = %g in %s/info.txt; "
	    "treating the cosmology as flat.\n", Om+Ol-1.0, dir);
  pos_factor = info.unit_l / RAMSES_MPC_IN_CM * h0 / info.aexp;
  vel_factor = info.unit_l / info.unit_t / RAMSES_KM_IN_CM;
  BOX_SIZE = info.boxlen * pos_factor;
  TOTAL_PARTICLES = h.total_particles;

  /* Particles from all files form one list, in file order. */
  nfiles = is_dir ? h.nfile : 1;
  if (is_dir && block >= 0) {
    if (num_blocks < 1 || block >= num_blocks) {
      fprintf(stderr, "[Error] Invalid block %"PRId64" of %"PRId64".\n",
	      block, num_blocks);
      exit(1);
    }
    particle_range(h.total_particles, block, num_blocks, &p_start, &to_read);
  }
  else { p_start = 0; to_read = -1; }  /* -1: everything */

  buffer = check_realloc(NULL, RAMSES_CHUNK*8, "Allocating RAMSES2 read buffer.");
  file_start = 0;
  out = *num_p;
  for (ifile=0; ifile<nfiles; ifile++) {
    if (is_dir)
      RAMSES_PATH(partname, "%s/part.%05"PRId64, dir, ifile+1);
    else RAMSES_PATH(partname, "%s", filename);
    input = ramses_open_part(partname, &h, &npart);

    /* The particle mass comes from the first particle of the snapshot, so
       every block gets the same value. */
    if (!mass_found && npart > 0) {
      ramses_read_column(input, npart, fmass, 0, 0, 1, buffer);
      mass_code = ramses_float(buffer, fmass->width, 0);
      mass_found = 1;
    }

    lo = (p_start > file_start) ? p_start - file_start : 0;
    hi = npart;
    if (to_read >= 0 && p_start + to_read - file_start < hi)
      hi = p_start + to_read - file_start;
    if (hi > lo) {
      *p = check_realloc(*p, (out + hi - lo)*sizeof(struct particle),
			 "Allocating particles.");
      for (done = lo; done < hi; done += n) {
	n = hi - done;
	if (n > RAMSES_CHUNK) n = RAMSES_CHUNK;
	for (k=0; k<3; k++) {
	  ramses_read_column(input, npart, fpos, k, done, n, buffer);
	  for (j=0; j<n; j++) {
	    x = ramses_float(buffer, fpos->width, j) * pos_factor;
	    xf = x;
	    if (xf >= BOX_SIZE) xf -= BOX_SIZE;
	    else if (xf < 0) xf += BOX_SIZE;
	    (*p)[out+j].pos[k] = xf;
	  }
	  ramses_read_column(input, npart, fvel, k, done, n, buffer);
	  for (j=0; j<n; j++)
	    (*p)[out+j].pos[k+3] = ramses_float(buffer, fvel->width, j) * vel_factor;
	}
	ramses_read_column(input, npart, fid, 0, done, n, buffer);
	for (j=0; j<n; j++) (*p)[out+j].id = ramses_int(buffer, fid->width, j);
	ramses_read_column(input, npart, fmass, 0, done, n, buffer);
	for (j=0; j<n; j++) {
	  m = ramses_float(buffer, fmass->width, j);
	  if (m != mass_code) {
	    fprintf(stderr, "[Error] Particle %"PRId64" of %s has mass %.9g, but "
		    "the first particle has %.9g.  Rockstar needs equal-mass "
		    "particles.\n", done+j, partname, m, mass_code);
	    exit(1);
	  }
	}
	out += n;
      }
    }
    fclose(input);
    file_start += npart;
    if (to_read >= 0 && file_start >= p_start + to_read && mass_found) break;
  }
  free(buffer);

  if (is_dir && ifile == nfiles && file_start != h.total_particles) {
    fprintf(stderr, "[Error] Part files in %s hold %"PRId64" particles; "
	    "part_header.txt says %"PRId64".\n", dir, file_start,
	    h.total_particles);
    exit(1);
  }
  if (!mass_found) {
    fprintf(stderr, "[Error] No particles found in %s.\n", filename);
    exit(1);
  }
  PARTICLE_MASS = mass_code * info.unit_d * pow(info.unit_l, 3)
    / RAMSES_MSUN_IN_G * h0;
  AVG_PARTICLE_SPACING = cbrt(PARTICLE_MASS / (Om*CRITICAL_DENSITY));

  /* Force resolution: the finest cell size, comoving.  The cfg value is
     replaced.  A FORCE_RES_PHYS_MAX equal to the old FORCE_RES was set
     from it by setup_config() (or by an earlier snapshot), so it follows
     the new value; an explicit, different physical cap is kept. */
  aexp_lock = ramses_read_aexp_lock(dir, block <= 0);
  level = ramses_top_level(&info, aexp_lock, mass_code, dir);
  old_force_res = FORCE_RES;
  FORCE_RES = ldexp(BOX_SIZE, -(int)level);
  if (FORCE_RES_PHYS_MAX == old_force_res) FORCE_RES_PHYS_MAX = FORCE_RES;

  if (block <= 0)
    fprintf(stderr, "[RAMSES2] %s: SCALE_NOW = %.17g, h0 = %.17g, Om = %.17g, "
	    "Ol = %.17g, BOX_SIZE = %.17g Mpc/h, PARTICLE_MASS = %.17g Msun/h, "
	    "TOTAL_PARTICLES = %"PRId64", pos_factor = %.17g, "
	    "vel_factor = %.17g, levelmax = %"PRId64", aexp_lock_refine = %g, "
	    "level = %"PRId64", FORCE_RES = BOX_SIZE/2^level = %.17g Mpc/h, "
	    "FORCE_RES_PHYS_MAX = %.17g Mpc/h\n", filename, SCALE_NOW, h0, Om,
	    Ol, BOX_SIZE, PARTICLE_MASS, TOTAL_PARTICLES, pos_factor,
	    vel_factor, info.levelmax, aexp_lock, level, FORCE_RES,
	    FORCE_RES_PHYS_MAX);
  *num_p = out;
}
