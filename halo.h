#ifndef HALO_H
#define HALO_H

/* Revision 7 adds the exclusive (_excl), mbound_tot and fof_id fields to
   upstream Rockstar's revision 2 layout (which has halfmass_radius).  Chosen
   to be distinct from upstream Rockstar (1, 2), Rockstar-Galaxies (2), the
   Rockstar-Galaxies exclusive-property revisions (3, 4), and the yt-project
   Rockstar exclusive revisions (5, 6; no halfmass_radius), so mismatched .bin
   catalogs are rejected at load rather than misread. */
#define HALO_FORMAT_REVISION 7

#include <stdint.h>

struct halo {
  int64_t id;
  float pos[6], corevel[3], bulkvel[3];
  float m, r, child_r, vmax_r, mgrav, vmax, rvmax, rs, klypin_rs, vrms,
    J[3], energy, spin, alt_m[4], Xoff, Voff, b_to_a, c_to_a, A[3],
    b_to_a2, c_to_a2, A2[3],
    bullock_spin, kin_to_pot, m_pe_b, m_pe_d, halfmass_radius;
  int64_t num_p, num_child_particles, p_start, desc, flags, n_core;
  float min_pos_err, min_vel_err, min_bulkvel_err;

  /* Exclusive properties: computed using only particles directly assigned
     to this halo (particles assigned to subhalos at any level excluded).
     Potential/unbinding/centers are shared with the inclusive calculation. */
  float m_excl, mgrav_excl, r_excl, vmax_excl, rvmax_excl, vrms_excl,
    rs_excl, klypin_rs_excl, alt_m_excl[4];
  /* Bound mass with NO radial cut (summed to the full halo extent, not the SO
     radius), for a like-for-like comparison with finders such as Subfind and
     VELOCIraptor.  mbound_tot is inclusive of substructure; mbound_tot_excl
     excludes it (particles with flags==1 only). */
  float mbound_tot, mbound_tot_excl;
  /* Id of the 3D FOF group (linking length FOF_LINKING_LENGTH) the halo was
     found in.  Halos sharing a fof_id came from the same group; groups that
     span several writers are stitched first, so they keep one id.  Set by
     find_subs(); -1 for a halo that did not come from find_subs(). */
  int64_t fof_id;
};

struct extra_halo_info {
  int64_t child, next_cochild, prev_cochild;
  int64_t sub_of, ph;
  float max_metric;
};

#endif /* HALO_H */
