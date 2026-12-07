# def initial_sandwich_panel_3D_geometry():
## Initial design input file 
#
# *** THIS SCRIPT HAS TO BE CUSTOMIZED BY THE USER ***
#
# In this file, you must create two matrices that describe the initial
# design of bars.
#
# The first matrix contains the IDs (integer) and coordinates of the
# endpoints of the bars (point_matrix).
#
# The second matrix defines the IDs of the points that make up each bar.
# This matrix also sets the initial value of each bar's size variable, and
# the initial bar radius (half-width of the bar in 2-d).
#
# Note that this way of defining the bars allows for bars to be 'floating'
# (if the endpoints of a bar are not shared by any other bar) or
# 'connected' (if two or more bars share the same endpoint).
#

# *** Do not modify the line below ***
import numpy as np
# global FE, GEOM 

# Format of point_matrix is [ point_id, x, y] for 2-d problems, and 
# [ point_id, x, y, z] for 3-d problems)

point_matrix = np.array( (
    (  1 ,  1.50 , 1.50 , 0.0 ) ,
    (  2 ,  1.50 , 1.50 , 9.0 ) ,
    (  3 ,  4.50 , 1.50 , 0.0 ) ,
    (  4 ,  4.50 , 1.50 , 9.0 ) ,
    (  5 ,  7.50 , 1.50 , 0.0 ) ,
    (  6 ,  7.50 , 1.50 , 9.0 ) ,
    (  7 ,  1.50 , 4.50 , 0.0 ) ,
    (  8 ,  1.50 , 4.50 , 9.0 ) ,
    (  9 ,  4.50 , 4.50 , 0.0 ) ,
    ( 10 ,  4.50 , 4.50 , 9.0 ) ,
    ( 11 ,  7.50 , 4.50 , 0.0 ) ,
    ( 12 ,  7.50 , 4.50 , 9.0 ) ,
    ( 13 ,  1.50 , 7.50 , 0.0 ) ,
    ( 14 ,  1.50 , 7.50 , 9.0 ) ,
    ( 15 ,  4.50 , 7.50 , 0.0 ) ,
    ( 16 ,  4.50 , 7.50 , 9.0 ) ,
    ( 17 ,  7.50 , 7.50 , 0.0 ) ,
    ( 18 ,  7.50 , 7.50 , 9.0 ) ) )

# Format of bar_matrix is [ bar_id, pt1, pt2, alpha, w/2 ], where alpha is
# the initial value of the bar's size variable, and w/2 the initial radius
# of the bar.
#
bar_matrix = np.array( (
    (  1 , 1 , 2 , 0.5, 0.6 ) ,
    (  2 , 3 , 4 , 0.5, 0.6 ) ,
    (  3 , 5 , 6 , 0.5, 0.6 ) ,
    (  4 , 7 , 8 , 0.5, 0.6 ) ,
    (  5 , 9 ,10 , 0.5, 0.6 ) ,
    (  6 ,11 ,12 , 0.5, 0.6 ) ,
    (  7 ,13 ,14 , 0.5, 0.6 ) ,
    (  8 ,15 ,16 , 0.5, 0.6 ) ,
    (  9 ,17 ,18 , 0.5, 0.6 ) ) )

# *** Do not modify the code below ***
GEOM['initial_design']['point_matrix'] = point_matrix
GEOM['initial_design']['bar_matrix'] = bar_matrix

NOP = GEOM['initial_design']['point_matrix'].shape[0]
NOB = GEOM['initial_design']['bar_matrix'].shape[0]

GEOM['n_point'] = GEOM['initial_design']['point_matrix'].shape[0]
GEOM['n_bar'] = GEOM['initial_design']['bar_matrix'].shape[0]

print('initialized ' + str(FE['dim']) + 'd initial design with ' + 
    str( GEOM['initial_design']['point_matrix'].shape[0] ) + ' points and ' +
    str( GEOM['initial_design']['bar_matrix'].shape[0] ) + ' bars\n' )