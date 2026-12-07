c
      subroutine icfd_userdefinedbc(eqtype,dimf,time,dt,
     &     i,pid,dragarray,
     &     pidsurarray,npids,nod,
     &     vel1,vel2,pre,rho,visc,lnnod,
     &     lcv)
c user defined routine returning lcv function of input variables
c
c     eqtype=1 pressure equation
c     eqtype=2 velocity equation
c     eqtype=3 temperature equation
c     dimf (for eqtype=2 only) : 1,2,3 for X,Y,Z axis respectfully
c     time and dt : current icfd time and timestep
c     i : internal node identifier on which the BC should be applied (base 0).
c     pid : surface part id on which the BC is applied
c     dragarray : mindex of size nbr surface part*12 containing all drag info
c                 for the different PIDs (ID given in pidsurarray)
c     pidsurarray : mindex of size nbr surface part containing all surface PIDs
c     npids : nbr surface parts
c     nod : mindex of size 3*number of nodes containing coordinates
c     vel1,vel2 : mindex of size 3*numberof nodes containing velocity at 
c                 current and previous timestep
c     pre, rho, visc : mindex of size number of nodes containing pressure,
c                      density,viscosity for all nodes
c     lnnod : nbr of nodes recognized by local cpu
c    
c     for example to access coordinates of node i one can do :
c           coord(1)=r_mem(nod+3*i  )
c           coord(2)=r_mem(nod+3*i+1)
c           coord(3)=r_mem(nod+3*i+2)
c     to acces pressure : press = r_mem(pre+i)
c     to access X-vel : vel(1)= r_mem(vel1+3*i  ) etc
c
c
      implicit none
      include 'iounits.inc'
      integer*8 node_data
      integer*8 adjcncy_data
      integer*8 adjcncy_ladj, adjcncy_madj, adjcncy_nadj, adjcncy_nfac
      integer*8 id_elem, id_elem_shl, ith_nodes
      integer*8 dm_xcf, dm_x_em
      integer*8 pmapf_h_pfem, pmapf_cf_pfem
      integer*8 pmapf_t_pfem, pmapf_s_pfem
      integer*8 pfem_fsi_faces, pfem_fsi_shells, pfem_freesurf_faces
      integer*8 pfem_conn, pfem_ele_ids
      integer*8 pfem_nd_positions, pfem_node_ids
      integer*8 pfem_conn_tetrahedra, pfem_tetra_gbl
      integer*8 pfem_conn_pyramids, pfem_pyram_gbl
      integer*8 pfem_conn_wedges, pfem_wedge_gbl
      integer*8 pfem_conn_hexahedra, pfem_hex_gbl
!
      integer*8 cese_parts
!
      integer*8 sound_node_ids, sound_nd_positions
      integer*8 pmap_sld_cf, pmap_sld_em
      integer*8 pmapf_h_cf, pmapf_h_em
      integer*8 pmapf_t_cf, pmapf_t_em
      integer*8 pmapf_s_cf, pmapf_s_em
      integer*8 pmap_outside_face, pmap_outside_face2
!
      integer*8 ordered_hex_eles
      integer*8 ordered_beams
      integer*8 ordered_tshells
!
      integer*8 set_of_seg_sets, set_of_segsets_info
!
!  CESE, 1, and EM-specific mesh-related mappings
!
      integer*8 nds_em_aironly, mesh_lc_air
      integer*8 mesh_edges_em, mesh_qfaces_em, mesh_tfaces_em
      integer*8 mesh_ifaces_conn_em, mesh_iedges_conn_em
      integer*8 mesh_shfaces_conn_em, mesh_shedges_conn_em
      integer*8 mesh_bcfaces_conn_em, mesh_bcedges_conn_em
      integer*8 mesh_BEMnds_em, mesh_BEMedges_em
      integer*8 mesh_BEMqfaces_em, mesh_BEMtfaces_em
      integer*8 mesh_BEM2full_edgmap_em
      integer*8 mesh_BEM2full_qfcemap_em, mesh_BEM2full_tfcemap_em
      integer*8 mesh_BEMndsconn_em, mesh_BEMedgeconn_em
      integer*8 mesh_BEMTreeEdges_em,mesh_BEMEdgesPriority_em
      integer*8 mesh_BEMNodesBcs_em,mesh_edgeNumElement
      integer*8 em_numNeighbourFaces,em_neighbourFaces
!
      integer*8 adj_struct, adj_em_struct, em_cond_parts, pplist_em
      integer*8 sh_adj_struct, emsh_adj_struct
      integer*8 ext_sld_rects, ext_sld_id_eles
      integer*8 ext_emsld_rects, ext_emsld_id_eles
      integer*8 ext_sh_lines, ext_sh_id_eles
      integer*8 ext_emsh_lines, ext_emsh_id_eles
!
      integer*8 pfem_vol_parts, pfem_surf_parts
      integer*8 cese_meshvol_parts, cese_surf_parts
      integer*8 mesh_vol_solverparts
      integer*8 mesh_vol_part_set, mesh_surf_part_set
      integer*8 mesh_vol_part_setinfo, mesh_surf_part_setinfo
!      integer*8  mesh_vol_surfPIDs
!
      common/mesh_ptrs/                                                 &
     &   node_data, adjcncy_data,                                       &
     &   adjcncy_ladj, adjcncy_madj, adjcncy_nadj, adjcncy_nfac,        &
     &   id_elem, id_elem_shl, ith_nodes,                               &
     &   dm_xcf, dm_x_em,                                               &
     &   pmapf_h_pfem, pmapf_cf_pfem,                                   &
     &   pmapf_t_pfem, pmapf_s_pfem,                                    &
     &   pfem_fsi_faces, pfem_fsi_shells, pfem_freesurf_faces,          &
     &   pfem_conn, pfem_ele_ids, pfem_nd_positions, pfem_node_ids,     &
     &   pfem_conn_tetrahedra, pfem_tetra_gbl,                          &
     &   pfem_conn_pyramids, pfem_pyram_gbl,                            &
     &   pfem_conn_wedges, pfem_wedge_gbl,                              &
     &   pfem_conn_hexahedra, pfem_hex_gbl,                             &
     &   cese_parts,                                                    &
     &   sound_node_ids, sound_nd_positions,                            &
     &   pmap_sld_cf, pmap_sld_em,                                      &
     &   pmapf_h_cf, pmapf_h_em,                                        &
     &   pmapf_t_cf, pmapf_t_em,                                        &
     &   pmapf_s_cf, pmapf_s_em,                                        &
     &   pmap_outside_face, pmap_outside_face2,                         &
     &   ordered_hex_eles,                                              &
     &   ordered_beams,                                                 &
     &   ordered_tshells,                                               &
     &   set_of_seg_sets, set_of_segsets_info,                          &
!  CESE, 1, and EM-specific mesh-related mappings
     &   nds_em_aironly, mesh_lc_air,                                   &
     &   mesh_edges_em, mesh_qfaces_em, mesh_tfaces_em,                 &
     &   mesh_ifaces_conn_em, mesh_iedges_conn_em,                      &
     &   mesh_shfaces_conn_em, mesh_shedges_conn_em,                    &
     &   mesh_bcfaces_conn_em, mesh_bcedges_conn_em,                    &
     &   mesh_BEMnds_em, mesh_BEMedges_em,                              &
     &   mesh_BEMqfaces_em, mesh_BEMtfaces_em,                          &
     &   mesh_BEM2full_edgmap_em,                                       &
     &   mesh_BEM2full_qfcemap_em, mesh_BEM2full_tfcemap_em,            &
     &   mesh_BEMndsconn_em, mesh_BEMedgeconn_em,                       &
     &   mesh_BEMTreeEdges_em,mesh_BEMEdgesPriority_em,                 &
     &   mesh_BEMNodesBcs_em,mesh_edgeNumElement,                       &
     &   em_numNeighbourFaces,em_neighbourFaces,                        &
!
     &   adj_struct, adj_em_struct, em_cond_parts, pplist_em,           &
     &   sh_adj_struct, emsh_adj_struct,                                &
     &   ext_sld_rects, ext_sld_id_eles,                                &
     &   ext_emsld_rects, ext_emsld_id_eles,                            &
     &   ext_sh_lines, ext_sh_id_eles,                                  &
     &   ext_emsh_lines, ext_emsh_id_eles,                              &
     &   pfem_vol_parts, pfem_surf_parts,                               &
     &   cese_meshvol_parts, cese_surf_parts,                           &
     &   mesh_vol_solverparts,                                          &
     &   mesh_vol_part_set, mesh_surf_part_set,                         &
     &   mesh_vol_part_setinfo, mesh_surf_part_setinfo
!    &   mesh_vol_surfPIDs
!
      integer                                                           &
     &   numelhcf, numelh_em,                                           &
     &   numelscf, numnpcf, numnp_em,                                   &
     &   numnpall, numelhall, numelsall,                                &
     &   numnp_sld_cf, numnp_sld_em,                                    &
     &   numf_h_cf, numf_h_em,                                          &
     &   numf_t_cf, numf_t_em,                                          &
     &   numf_s_cf, numf_s_em,                                          &
     &   num_outside_faces,                                             &
     &   ihndl_xcf, ihndl_x_em,                                         &
     &   nshhflx, nshsflx,                                              &
     &   ndcfthl, nd_em_thl, ndcfth, nd_em_th
!
      integer use_dualcese_dt
      integer missing_str
      integer                                                           &
     &   ihdl_struct_adj, ihdl_em_struct_adj,                           &
     &   ihdl_sh_struct_adj, ihdl_emsh_struct_adj,                      &
     &   numnp_sound, stoc_active,                                      &
!                                                                        
     &   ihndl_PFEMvolParts, ihndl_PFEMsurfParts,                       &
     &   pfem_nparts, pfem_nsurfparts,                                  &
     &   nMeshVolParts,                                                 &
     &   num_pfem_fsi_faces, num_pfem_fsi_shells, num_pfem_fsurf_faces, &
     &   num_pfem_nd_sets, num_pfem_ele_sets,                           &
     &   num_pfem_part_sets, num_pfem_seg_sets,                         &
!                                                                        
     &   ihndl_cese_meshvolparts, ihndl_cese_surfparts,                 &
     &   cese_nmeshvolparts, cese_nsurfparts,                           &
!                                                                        
     &   nceseParts, ioff_cese_parts, ioff_PFEMparts, ioff_nparts,      &
     &   ioff_cese_msrfparts, ioff_cese_ssidparts,                      &
     &   ioff_cese_shparts, ioff_cese_beamparts,                        &
     &   numelh_pfem, numnp_pfem,                                       &
     &   num_pfem_hexahedra,                                            &
     &   num_pfem_tets, num_pfem_pyrmids, num_pfem_wedges,              &
     &   numf_h_pfem, numf_t_pfem, numf_s_pfem, numf_cf_pfem,           &
!                                                                        
     &   isadj_len, isadj_len_em,                                       &
     &   ih_sound_nd_ids, ih_sound_nd_pos, use_chem,                    &
     &   use_stoc_particles, use_tbx_stoc_particles,                    &
     &   use_spray_stoc_particles
!  MESH:
      integer mesh_nvol_sets, mesh_nsurf_sets,                          &
     &        mesh_vol_part_set_off, mesh_surf_part_set_off,            &
     &        numnds_ext_shell_faces, numnds_ext_solid_faces             
!
!  EM-specific mesh-related mappings
      integer                                                           &
     &   ihdl_nds_em_aironly, ihdl_lc_air, ihdl_edges_em,               &
     &   ihdl_qfaces_em, ihdl_tfaces_em,                                &
     &   ihdl_iedges_conn_em, ihdl_ifaces_conn_em,                      &
     &   ihdl_shedges_conn_em, ihdl_shfaces_conn_em,                    &
     &   ihdl_bcedges_conn_em, ihdl_bcfaces_conn_em,                    &
     &   ihdl_BEMqfaces_em, ihdl_BEMtfaces_em,                          &
     &   ihdl_BEMnds_em, ihdl_BEMedges_em,                              &
     &   ihdl_BEM2full_edgmap_em,                                       &
     &   ihdl_BEM2full_qfcemap_em, ihdl_BEM2full_tfcemap_em,            &
     &   ihdl_BEMndsconn_em, ihdl_BEMedgeconn_em,                       &
     &   ihdl_BEMtreeEdges_em,ihdl_BEMEdgesPriority_em,                 &
     &   ihdl_BEMNodesBcs_em,ihdl_edgeNumElement,                       &
     &   ihdl_numNeighbourFaces,ihdl_neighbourFaces,                    &
     &   ihdl_out_emsld, ihdl_cfdsld,                                   &
!
     &   ihdl_cond_parts, ihdl_pplist_em,                               &
     &   comm_em, npp_em, lam_em, comm_full, npp_full, lam_full,        &
!
!  lengths of EM-specific mesh-related data structures
     &   iem_bc_cnt, numnds_em_aironly,                                 &
     &   numnds_tot,  nedg_tot_em,                                      &
     &   nqface_tot_em, ntface_tot_em,                                  &
     &   nconn_em_edges, nconn_em_faces,                                &
     &   mesh_em_numBEMnodes, mesh_em_numBEMedges,                      &
     &   nBEMqfaces_em, nBEMtfaces_em, nBEMfaces_em,                    &
     &   nedgSld_em,nqfaceSld_em,ntfaceSld_em,                          &
     &   nBEMTreeEdges,                                                 &
!
     &   cese_mesh_extract
	integer n_set_of_seg_sets, seg_sets_set_off
!
      common/meshinfo/                                                  &
     &   numelhcf, numelh_em,                                           &
     &   numelscf, numnpcf, numnp_em,                                   &
     &   numnpall, numelhall, numelsall,                                &
     &   numnp_sld_cf, numnp_sld_em,                                    &
     &   numf_h_cf, numf_h_em,                                          &
     &   numf_t_cf, numf_t_em,                                          &
     &   numf_s_cf, numf_s_em,                                          &
     &   num_outside_faces,                                             &
     &   ihndl_xcf, ihndl_x_em,                                         &
     &   nshhflx, nshsflx,                                              &
     &   ndcfthl, nd_em_thl, ndcfth, nd_em_th,                          &
!                                                                        
     &   n_set_of_seg_sets, seg_sets_set_off,                           &
     &   use_dualcese_dt, missing_str,                                  &
!
     &   ihdl_struct_adj, ihdl_em_struct_adj,                           &
     &   ihdl_sh_struct_adj, ihdl_emsh_struct_adj,                      &
     &   numnp_sound, stoc_active,                                      &
!                                                                        
     &   ihndl_PFEMvolParts, ihndl_PFEMsurfParts,                       &
     &   pfem_nparts, pfem_nsurfparts,                                  &
     &   nMeshVolParts,                                                 &
     &   num_pfem_fsi_faces, num_pfem_fsi_shells, num_pfem_fsurf_faces, &
     &   num_pfem_nd_sets, num_pfem_ele_sets,                           &
     &   num_pfem_part_sets, num_pfem_seg_sets,                         &
!                                                                        
     &   ihndl_cese_meshvolparts, ihndl_cese_surfparts,                 &
     &   cese_nmeshvolparts, cese_nsurfparts,                           &
!                                                                        
     &   nceseParts, ioff_cese_parts, ioff_PFEMparts, ioff_nparts,      &
     &   ioff_cese_msrfparts, ioff_cese_ssidparts,                      &
     &   ioff_cese_shparts, ioff_cese_beamparts,                        &
     &   numelh_pfem, numnp_pfem,                                       &
     &   num_pfem_hexahedra,                                            &
     &   num_pfem_tets, num_pfem_pyrmids, num_pfem_wedges,              &
     &   numf_h_pfem, numf_t_pfem, numf_s_pfem, numf_cf_pfem,           &
!                                                                        
     &   isadj_len, isadj_len_em,                                       &
     &   ih_sound_nd_ids, ih_sound_nd_pos, use_chem,                    &
     &   use_stoc_particles, use_tbx_stoc_particles,                    &
     &   use_spray_stoc_particles,                                      &
!  MESH:                                                                 
     &   mesh_nvol_sets, mesh_nsurf_sets,                               &
     &   mesh_vol_part_set_off, mesh_surf_part_set_off,                 &
     &   numnds_ext_shell_faces, numnds_ext_solid_faces,                &
!
!  EM-specific mesh-related mappings
     &   ihdl_nds_em_aironly, ihdl_lc_air, ihdl_edges_em,               &
     &   ihdl_qfaces_em, ihdl_tfaces_em,                                &
     &   ihdl_iedges_conn_em, ihdl_ifaces_conn_em,                      &
     &   ihdl_shedges_conn_em, ihdl_shfaces_conn_em,                    &
     &   ihdl_bcedges_conn_em, ihdl_bcfaces_conn_em,                    &
     &   ihdl_BEMqfaces_em, ihdl_BEMtfaces_em,                          &
     &   ihdl_BEMnds_em, ihdl_BEMedges_em,                              &
     &   ihdl_BEM2full_edgmap_em,                                       &
     &   ihdl_BEM2full_qfcemap_em, ihdl_BEM2full_tfcemap_em,            &
     &   ihdl_BEMndsconn_em, ihdl_BEMedgeconn_em,                       &
     &   ihdl_BEMtreeEdges_em,ihdl_BEMEdgesPriority_em,                 &
     &   ihdl_BEMNodesBcs_em,ihdl_edgeNumElement,                       &
     &   ihdl_numNeighbourFaces, ihdl_neighbourFaces,                   &
     &   ihdl_out_emsld, ihdl_cfdsld,                                   &
!
     &   ihdl_cond_parts, ihdl_pplist_em,                               &
     &   comm_em, npp_em, lam_em, comm_full, npp_full, lam_full,        &
!
!  lengths of EM-specific mesh-related data structures
     &   iem_bc_cnt, numnds_em_aironly,                                 &
     &   numnds_tot,  nedg_tot_em,                                      &
     &   nqface_tot_em, ntface_tot_em,                                  &
     &   nconn_em_edges, nconn_em_faces,                                &
     &   mesh_em_numBEMnodes, mesh_em_numBEMedges,                      &
     &   nBEMqfaces_em, nBEMtfaces_em, nBEMfaces_em,                    &
     &   nedgSld_em,nqfaceSld_em,ntfaceSld_em,                          &
     &   nBEMTreeEdges,                                                 &
!
     &   cese_mesh_extract
!
      real                                                              &
     &   ttcese, dt1cese, dt2cese, tt_em, dt1_em, dt2_em,               &
     &   tplot_next_save
      common/meshinfo2/                                                 &
     &   ttcese, dt1cese, dt2cese, tt_em, dt1_em, dt2_em,               &
     &   tplot_next_save
!
      logical                                                           &
     &   usefl_elm, usefl_cese, use_em, is_fsi, use_radfft,             &
     &   cese_wPFEMmesh, pfem_force_conj_heat, use_dualcese,            &
     &   new_d3plot_output, has_ins_and_cese, is_cht,                   &
     &	 use_pfem, pfem_ready2plot, involves_prog_burn
      common/meshinfo3/                                                 &
     &   usefl_elm, usefl_cese, use_em, is_fsi, use_radfft,             &
     &   cese_wPFEMmesh, pfem_force_conj_heat, use_dualcese,            &
     &   new_d3plot_output, has_ins_and_cese, is_cht,                   &
     &	 use_pfem, pfem_ready2plot, involves_prog_burn
!
      logical have_hex_ele_map, have_beam_ele_map, have_tshell_ele_map
      common /meshmap_data/                                             &
     &   have_hex_ele_map, have_beam_ele_map, have_tshell_ele_map
!
! The sizes of the above common blocks.  Used in the restart and dump
! routines.
      integer MSHBLKSIZE
      parameter (MSHBLKSIZE=137)
      integer MSHBLKSIZE2
      parameter (MSHBLKSIZE2=7)
      integer MSHBLKSIZE3
      parameter (MSHBLKSIZE3=14)
      logical ilogtrans(MSHBLKSIZE3)
      equivalence(usefl_elm, ilogtrans)
!
      integer SOLID_NODE_BIT 
      parameter(SOLID_NODE_BIT = 1)
      integer CESE_NODE_BIT
      parameter(CESE_NODE_BIT = 4)
      integer TSHELL_NODE_BIT, BEAM_NODE_BIT, SHELL_NODE_BIT
      parameter(TSHELL_NODE_BIT = 8)
      parameter(BEAM_NODE_BIT = 16)
      parameter(SHELL_NODE_BIT = 32)
      integer EM_NODE_BIT
      parameter(EM_NODE_BIT = 64)
      integer PFEM_NODE_BIT
      parameter(PFEM_NODE_BIT = 128)
      integer SOUND_NODE_BIT
      parameter(SOUND_NODE_BIT = 256)
!
      integer TYPE_SOLID_ELE, TYPE_BEAM_ELE
      integer TYPE_SHELL_ELE, TYPE_TSHELL_ELE
      parameter(TYPE_SOLID_ELE = 2)
      parameter(TYPE_BEAM_ELE = 3)
      parameter(TYPE_SHELL_ELE = 4)
      parameter(TYPE_TSHELL_ELE = 5)
!
      integer TYPE_SOLID_NODE
      parameter(TYPE_SOLID_NODE = 1)
!
      integer EXTENDED_TYPE_MIN
      parameter (EXTENDED_TYPE_MIN = 1000)
!
      integer TYPE_CE_SE_NODE, TYPE_CE_SE_ELE, TYPE_CE_SE_SEG
      parameter(TYPE_CE_SE_NODE = 1006)
      parameter(TYPE_CE_SE_ELE  = 1007)
      parameter(TYPE_CE_SE_SEG =  1008)
!
      integer TYPE_PFEM_NODE, TYPE_PFEM_ELE, TYPE_PFEM_SEG
      parameter(TYPE_PFEM_NODE = 2006)
      parameter(TYPE_PFEM_ELE =  2007)
      parameter(TYPE_PFEM_SEG =  2008)
!
      integer TYPE_RADIATION_NODE
      parameter(TYPE_RADIATION_NODE = 3006)
!
      integer TYPE_EM_NODE, TYPE_EM_ELE, TYPE_EM_SEG
      parameter(TYPE_EM_NODE = 4006)
      parameter(TYPE_EM_ELE =  4007)
      parameter(TYPE_EM_SEG =  4008)
!
      integer iface(4,6,5),nface(5),nvert(6),ivert(8,6)
      integer nedg_ddf(3), edge_ddf(2,12,3)
      integer face_ndl_ddf(4,6,3), face_edl_ddf(4,6,3)
      integer iface_edge(2,4,2)
      integer dynanodes2femster(8,3)
      integer dynafaces2femster(6,3)
      common /data4meshes/ iface, nface, nvert, ivert,                  &
     &   nedg_ddf, edge_ddf, face_ndl_ddf, face_edl_ddf,                &
     &   iface_edge, dynanodes2femster, dynafaces2femster
!
      integer TYPE_MECH_PACKAGE
      parameter(TYPE_MECH_PACKAGE = 0)
!
      integer TYPE_CESE_PACKAGE
      parameter(TYPE_CESE_PACKAGE = 1)
!
      integer TYPE_CESE_PARTICLES_PACKAGE
      parameter(TYPE_CESE_PARTICLES_PACKAGE = 3)
!
      integer TYPE_CESE_ACOUSTICS_PACKAGE
      parameter(TYPE_CESE_ACOUSTICS_PACKAGE = 4)
!
      integer TYPE_DUALCESE_PACKAGE
      parameter(TYPE_DUALCESE_PACKAGE = 5)
!
      integer TYPE_EM_PACKAGE
      parameter(TYPE_EM_PACKAGE = 10)
!
      integer TYPE_PFEM_PACKAGE
      parameter(TYPE_PFEM_PACKAGE = 20)
!
      integer TYPE_PFEM_SURF_PART
      parameter(TYPE_PFEM_SURF_PART = 21)
!
      integer TYPE_PFEM_PARTICLES_PACKAGE
      parameter(TYPE_PFEM_PARTICLES_PACKAGE = 22)
!
      integer TYPE_PFEM_ACOUSTICS_PACKAGE
      parameter(TYPE_PFEM_ACOUSTICS_PACKAGE = 23)
!
!     dynamic memory allocation stuff.  This has to be a C style 
!     include because of the use of integer*8
!
      integer i_mem(0:1)
      real r_mem(0:1)
      integer*4 i4_mem(0:1)
      integer*8 i8_mem(0:1)
      real*4 r4_mem(0:1)
      real*8 r8_mem(0:1)
      real*8 real8_mem
      integer*8 m_mem(0:1)
      integer*8 mem8_blk(0:15)
      common/dynmem/real8_mem(0:15)
      equivalence (i_mem,r_mem,i8_mem,r8_mem,real8_mem,i4_mem,r4_mem,   &
     &  m_mem,mem8_blk)
      integer*8 mem_alloc, mems_alloc,mem_realloc, memh_ptr
      integer mem_length,memh_alloc,memh_realloc,memh_length
      integer memh_enum,memh_enums,memh_attach
!      integer mem_newmark,mem_getmark,memh_getmark
      integer*8 memh_detach,memh_ralloc
      integer*8 m_to_m8
      integer*8 m_to_mm
      integer*8 m8_to_m
      integer*8 m_to_m4
      integer*8 mptr_to_m
      external mem_alloc, mems_alloc, mem_realloc, mem_length
      external memh_alloc, memh_realloc, memh_length, memh_ptr
      external memh_enum,memh_attach,memh_detach,memh_ralloc
      external memh_enums
      external m_to_m8
      external m_to_mm
      external m8_to_m
      external m_to_m4
      external mptr_to_m
      integer*8 dm_xtpz
      integer*8 dm_n45
      integer len_n45,len_n46
      common/dynmem1/                                                   &
     & dm_xtpz,                                                         &
     & dm_n45          
      common/dynmem1l/len_n45,len_n46
!
      integer*8 mem_allocm,mems_allocm,mem_reallocm,mem_loc
      integer memh_allocm,memh_reallocm
      external mem_allocm,mems_allocm,mem_reallocm,mem_loc
      external memh_allocm,memh_reallocm
      integer*8 mem_allocmchk,mem_allocchk,mems_allocmchk
      integer*8 mems_allocchk,mem_reallocmchk,mem_reallocchk
      integer memh_allocmchk,memh_allocchk
      external mem_allocmchk,mem_allocchk,mems_allocmchk
      external mems_allocchk,mem_reallocmchk,mem_reallocchk
      external memh_allocmchk,memh_allocchk
      integer eqtype,dimf
      real time,dt
      integer i,pid,npids,lnnod
      integer*8 dragarray,pidsurarray,nod,vel1,vel2,pre,rho,visc
      real lcv
      lcv=3.
      return
      end
      subroutine icfd_usercircuit(pidsur,nsteps,
     &     time,dt,flux,flux1,flux2,press1,press2,
c
     &        lcv)
      implicit none
      include 'iounits.inc'
c pidsur : icfd surface part ID
c nsteps : current ICFD step
c time : current ICFD time
c dt : current ICFD timestep
c flux : flow rate at time t
c flux1 : flow rate at time t_n-1 i.e at previous timestep
c flux2: flow rate at time t_n-2 i.e two time steps previously
c press1/press2 : pressure at previous timestep and two timesteps back
c pinit : Initial PRessure i.e Pressure given in *ICFD_INITIAL
c lcv : value which needs to be returned by the circuit equation i.e Pressure
c       value
      integer pidsur,nsteps
      real time,dt,flux,flux1,flux2,press1,press2
      real lcv
ccccc
      real pinit
      real r1,term1,c1,l1,r2,dflux,dflux2
      real rd,cd,rp,term2,term3,term4
      r1=5.
      c1=31.02
      pinit=1.2
      l1=0.
      r2=0.
      write(*,*)'enterusewind'
      if (r1.eq.0.) then
         term1=0.
      else
         term1=1/r1
      endif
      if (nsteps.le.2) then
         dflux=0.
         dflux2=0.
      elseif (nsteps.le.3) then
         dflux=(flux-flux1)/dt
         dflux2=0.
      else
         dflux=(flux-flux1)/dt
         dflux2=(flux+flux2-2*flux1)/(dt**2)
      endif
cccccccccc
      Rp=150.
      Rd=700.
      Cd=0.001
      term1=(Rp+Rd)*flux
      term2=Rp*Rd*Cd*dflux
      term3=press1/dt*Rd*Cd
      term4=(1.+Rd*Cd/dt)
ccccccccccc
      if (nsteps.le.1) then
         lcv=0.
      else
         lcv=((flux*(1+term1*r2)+(C1*r2+term1*l1)*dflux+l1*c1*dflux2)
     &        +C1/dt*press1)/
     &        (term1+c1/dt)
          lcv=(term1+term2+term3)/term4
       endif
       write(*,*)'lcvvvin',time,lcv
 18   continue
      return
      end
