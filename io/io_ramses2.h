#ifndef _IO_RAMSES2_H_
#define _IO_RAMSES2_H_
#include <stdint.h>
#include "../particle.h"

/* Reads RAMSES2 / mini-ramses particle outputs (part.NNNNN files).

   If filename is a directory (an output_NNNNN folder), the particles of all
   its part.NNNNN files are treated as one list in file order, and only the
   slice [block, num_blocks] of that list is read (the whole list if
   block < 0).  This lets several readers share one large part file.
   If filename is a single part.NNNNN file, the whole file is read and block
   is ignored.

   Positions are converted to comoving Mpc/h, velocities to physical
   peculiar km/s, and birth_id is used as the particle ID.  SCALE_NOW, h0,
   Om, Ol, BOX_SIZE, TOTAL_PARTICLES, PARTICLE_MASS and AVG_PARTICLE_SPACING
   are set from info.txt, part_header.txt and the mass column. */
void load_particles_ramses2(char *filename, int64_t block, int64_t num_blocks,
			   struct particle **p, int64_t *num_p);

#endif /* _IO_RAMSES2_H_ */
