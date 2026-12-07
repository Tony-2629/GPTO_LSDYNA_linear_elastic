import os
import time
import subprocess
from lasso.dyna import D3plot, ArrayType, FilterType
import numpy as np
from geometry_projection import *
import matplotlib.pyplot as plt
import shutil
import pprint

#OPT['n_dv'] = 24
#OPT['fd_step_size'] = 1e-8
#FE['dim'] = 3
#OPT['functions'] = {}
#OPT['functions']['constraint_limit'] = [0.1]

def process(FE, OPT, GEOM):
    #print('RUNNING LSDYNA')
    #command = "%s i=%s ncpu=%d memory=144m" % (GEOM['LS_DYNA'], GEOM['inputFile'], GEOM['nCores'])
    #current_directory = os.getcwd()
    #working_directory_1 = os.path.join(current_directory, 'Case_I')
    #os.chdir(working_directory_1)
    sh_file = "LSDYNA_script.sh"
    command_HPC = os.path.join(GEOM['current_dir'],sh_file)
    startTime = time.perf_counter()
    #subprocess.call(command, shell=True)
    subprocess.run(['sbatch', command_HPC])
    #time.sleep(1)
    #
    # while(os.path.exists('kill_by_pid') or os.path.exists('disk.L.063.')):
    #    time.sleep(1)
    #
    endTime = time.perf_counter()
    JobTime = endTime - startTime
    report = 'FINISH SIMULATION RAW DATA in %d seconds' % JobTime
    #print(report)
    return True


def export_image_2D():
    print('EXPORTING IMAGE')
    command = "lsprepost c=command_2D.cfile -nographics"
    os.system(command)
    print('EXPORTING IMAGE')


def export_image_3D():
    print('EXPORTING IMAGE')
    command = "lspp410 c=command_3D.cfile"
    os.system(command)
    print('EXPORTING IMAGE')


def extract_data_2D_origin(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_shell_history_vars], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_shell_history_vars]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_0 = -OPT['cost'][0]
    #grad_theta_0 = np.zeros(n_dv)
    #grad_theta_0 = OPT['cost'][0:n_dv]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = OPT['cost'][1]
    #volume_sum = OPT['cost'][(2 * n_dv + 3)]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]
    #volume_sum = 27*10
    volume_frac = volume_dens / volume_sum
    #grad_volfrac = np.zeros(n_dv)
    #grad_volfrac = OPT['cost'][(n_dv + 2):(2 * n_dv + 2)] / volume_sum
    # output
    # compliance and compliance sensitivities
    OPT['compliance'] = theta_0
    #OPT['grad_compliance'] = grad_theta_0
    # The design sensitivity
    OPT['volume_fraction'] = volume_frac
    #OPT['grad_volume_fraction'] = grad_volfrac
    print(theta_0)
    #    print(OPT['grad_compliance'])
    print(volume_frac)
    #    print(OPT['grad_volume_fraction'])
    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT['functions']['f'][1]['grad'] = OPT['grad_volume_fraction']
    f = OPT['compliance']
    #g = OPT['grad_compliance']
    q = OPT['volume_fraction']
    h = OPT['volume_fraction']
    #h = OPT['volume_fraction'] - OPT['functions']['constraint_limit']
    #p = OPT['grad_volume_fraction']
    return f, q, h
def extract_data_2D_checking(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_shell_history_vars], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_shell_history_vars]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_0 = OPT['cost'][0]
    grad_theta_0 = np.zeros(n_dv)
    grad_theta_0 = OPT['cost'][2:n_dv+2]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    #volume_dens = OPT['cost'][( n_dv + 3)]
    #volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
    #                *FE['mesh_input']['box_dimensions'][2]
    volume_dens = OPT['cost'][(n_dv + 2)]
    volume_sum = OPT['cost'][(n_dv + 3)]
    volume_frac = volume_dens / volume_sum
    grad_volfrac = np.zeros(n_dv)
    grad_volfrac = OPT['cost'][(n_dv + 4):(2 * n_dv + 4)] / volume_sum
    # output
    # compliance and compliance sensitivities
    OPT['compliance'] = theta_0
    OPT['grad_compliance'] = grad_theta_0
    # The design sensitivity
    OPT['volume_fraction'] = volume_frac
    OPT['grad_volume_fraction'] = grad_volfrac
    f = OPT['compliance']
    g = grad_theta_0
    q = OPT['volume_fraction']
    h = OPT['volume_fraction'] - OPT['functions']['constraint_limit']
    p = OPT['grad_volume_fraction']
    return f, g, q, h, p

def extract_data_2D_FDM_checking(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_shell_history_vars], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_shell_history_vars]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_i = OPT['cost'][0]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = OPT['cost'][(n_dv + 2)]
    volume_sum = OPT['cost'][(n_dv + 3)]
    #volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
    #                *FE['mesh_input']['box_dimensions'][2]
    volume_frac = volume_dens / volume_sum
    # output
    f = theta_i
    g = volume_frac - OPT['functions']['constraint_limit']
    return f, g

def extract_data_2D_FDM(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_shell_history_vars], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_shell_history_vars]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_i = OPT['cost'][0]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = OPT['cost'][1]
    #volume_sum = OPT['cost'][(2 * n_dv + 3)]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]
    volume_frac = volume_dens / volume_sum
    # output
    # compliance and compliance sensitivities
    #OPT['compliance'] = theta_i
    # The design sensitivity
    #OPT['volume_fraction'] = volume_frac
    #    print(OPT['compliance'])
    #    print(OPT['grad_compliance'])
    #    print(OPT['volume_fraction'])
    #    print(OPT['grad_volume_fraction'])
    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT['functions']['f'][1]['grad'] = OPT['grad_volume_fraction']
    f = theta_i
    g = volume_frac - OPT['functions']['constraint_limit']
    return f, g

def extract_data_3D_origin(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_solid_history_variables], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_solid_history_variables]
    assert isinstance(hsv, object)
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_0 = -OPT['cost'][0]
    #grad_theta_0 = np.zeros(n_dv)
    #grad_theta_0 = OPT['cost'][0:n_dv]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = OPT['cost'][1]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
    #                *FE['mesh_input']['box_dimensions'][2]
    volume_frac = volume_dens / volume_sum
    #grad_volfrac = np.zeros(n_dv)
    #grad_volfrac = OPT['cost'][(n_dv + 2):(2 * n_dv + 2)] / volume_sum
    # output
    # compliance and compliance sensitivities
    OPT['compliance'] = theta_0
    #OPT['grad_compliance'] = grad_theta_0
    # The design sensitivity
    OPT['volume_fraction'] = volume_frac
    #OPT['grad_volume_fraction'] = grad_volfrac
    #    print(OPT['compliance'])
    #    print(OPT['grad_compliance'])
    #    print(OPT['volume_fraction'])
    #    print(OPT['grad_volume_fraction'])
    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT['functions']['f'][1]['grad'] = OPT['grad_volume_fraction']
    f = OPT['compliance']
    #g = grad_theta_0
    q = OPT['volume_fraction']
    h = OPT['volume_fraction'] - OPT['functions']['constraint_limit']
    #p = OPT['grad_volume_fraction']
    return f, q, h

def extract_data_3D_FDM(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_solid_history_variables], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_solid_history_variables]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_i = -OPT['cost'][0]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = OPT['cost'][1]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
                    *FE['mesh_input']['box_dimensions'][2]
    volume_frac = volume_dens / volume_sum
    # output
    # compliance and compliance sensitivities
    #OPT['compliance'] = theta_i
    # The design sensitivity
    #OPT['volume_fraction'] = volume_frac
    #    print(OPT['compliance'])
    #    print(OPT['grad_compliance'])
    #    print(OPT['volume_fraction'])
    #    print(OPT['grad_volume_fraction'])
    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT['functions']['f'][1]['grad'] = OPT['grad_volume_fraction']
    f = theta_i
    g = volume_frac - OPT['functions']['constraint_limit']
    return f, g

def extract_data_3D_FDM_checking(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_solid_history_variables], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_solid_history_variables]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_i = OPT['cost'][0]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = OPT['cost'][n_dv + 2]
    volume_sum = OPT['cost'][(n_dv + 3)]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
                    *FE['mesh_input']['box_dimensions'][2]
    volume_frac = volume_dens / volume_sum
    # output
    # compliance and compliance sensitivities
    #OPT['compliance'] = theta_i
    # The design sensitivity
    #OPT['volume_fraction'] = volume_frac
    #    print(OPT['compliance'])
    #    print(OPT['grad_compliance'])
    #    print(OPT['volume_fraction'])
    #    print(OPT['grad_volume_fraction'])
    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT['functions']['f'][1]['grad'] = OPT['grad_volume_fraction']
    f = theta_i
    g = volume_frac - OPT['functions']['constraint_limit']
    return f, g

def extract_data_3D_energy(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_filter={-1})
    stress = d3plot.arrays[ArrayType.element_solid_stress]
    strain = d3plot.arrays[ArrayType.element_solid_strain]
    hsv = d3plot.arrays[ArrayType.element_solid_history_variables]
    sdv = np.array(hsv)
    sum_hsv = np.sum(sdv, axis=1)
    sum_sdv = sum_hsv[0, 0, :]
    n_dv = OPT['n_dv']
    volume = 0.008
    sigma = np.array(stress)
    epsilon = np.array(strain)
    energy = sigma * epsilon
    SE = np.sum(energy, axis=3)
    SED = SE*volume
    # assign value
    OPT['cost'] = 2*np.sum(SED, axis=1)
    OPT['cost'] = OPT['cost'][0,0]
    print(OPT['cost'])
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_0 = OPT['cost']
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    volume_dens = sum_sdv[1]
    #volume_sum = sum_sdv[(2 * n_dv + 3)]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
                    *FE['mesh_input']['box_dimensions'][2]
    #print(volume_sum)
    volume_frac = volume_dens / volume_sum
    #grad_volfrac = np.zeros(n_dv)
    #grad_volfrac = sum_sdv[(n_dv + 2):(2 * n_dv + 2)] / volume_sum
    # output
    # compliance and compliance sensitivities
    OPT['compliance'] = theta_0
    # The design sensitivity
    OPT['volume_fraction'] = volume_frac
    #OPT['grad_volume_fraction'] = grad_volfrac
    f = OPT['compliance']
    q = OPT['volume_fraction']
    h = OPT['volume_fraction'] - OPT['functions']['constraint_limit']
    #p = OPT['grad_volume_fraction']
    return f, q, h

def extract_data_3D_checking(FE, OPT, GEOM):
    d3plot = D3plot("d3plot", state_array_filter=[ArrayType.element_solid_history_variables], state_filter={-1})
    hsv = d3plot.arrays[ArrayType.element_solid_history_variables]
    sdv = np.array(hsv)
    n_dv = OPT['n_dv']
    # assign value
    OPT['cost'] = np.sum(sdv, axis=1)
    shape = OPT['cost'].shape
    OPT['cost'] = OPT['cost'][0, 0, :]
    # compute and assign the value of compliance and compliance sensitivities(analytical method)
    theta_0 = OPT['cost'][0]
    grad_theta_0 = np.zeros(n_dv)
    grad_theta_0 = OPT['cost'][2:n_dv+2]
    # Compute the volume fraction and design sensitivities
    # Base on the last geometry projection
    #volume_dens = OPT['cost'][( n_dv + 3)]
    volume_sum = FE['mesh_input']['box_dimensions'][0]*FE['mesh_input']['box_dimensions'][1]\
                    *FE['mesh_input']['box_dimensions'][2]
    volume_dens = OPT['cost'][n_dv + 2]
    #volume_sum = OPT['cost'][(n_dv + 3)]
    volume_frac = volume_dens / volume_sum
    grad_volfrac = np.zeros(n_dv)
    grad_volfrac = OPT['cost'][(n_dv + 4):(2 * n_dv + 4)] / volume_sum
    # output
    # compliance and compliance sensitivities
    OPT['compliance'] = theta_0
    OPT['grad_compliance'] = grad_theta_0
    # The design sensitivity
    OPT['volume_fraction'] = volume_frac
    OPT['grad_volume_fraction'] = grad_volfrac
    #    print(OPT['compliance'])
    #    print(OPT['grad_compliance'])
    #    print(OPT['volume_fraction'])
    #    print(OPT['grad_volume_fraction'])
    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT['functions']['f'][1]['grad'] = OPT['grad_volume_fraction']
    f = OPT['compliance']
    g = grad_theta_0
    q = OPT['volume_fraction']
    h = OPT['volume_fraction'] - OPT['functions']['constraint_limit']
    p = OPT['grad_volume_fraction']
    return f, g, q, h, p

def performance_analysis(FE, OPT, GEOM):
    sh_file = "LSDYNA_script.sh"
    command_HPC = os.path.join(GEOM['current_dir'], sh_file)
    subprocess.run(['bash', command_HPC])
    return True


def nonlcon(FE, OPT, GEOM, dv):
    OPT['dv_old'] = OPT['dv'].copy()
    OPT['dv'] = dv.copy()
    # Update or perform the analysis
    '''
    if (OPT['dv'] != OPT['dv_old']).any():
        update_geom_from_dv(FE, OPT, GEOM)
        point_matrix = GEOM['current_design']['point_matrix']
        bar_matrix = GEOM['current_design']['bar_matrix']
        if (FE['dim'] == 2):
            with open('ZDATA.txt', 'w') as f:
                f.write('TEST INPUT DATA OF BARS\n')
                f.write('{:5d}{:5d}{:5d}\n'.format(GEOM['current_design']['point_matrix'].shape[0],
                                                   GEOM['current_design']['bar_matrix'].shape[0], FE['dim']))
                for i in range(GEOM['n_point']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}\n'.format(point_matrix[i][0],
                                                                   point_matrix[i][1], point_matrix[i][2]))
                for i in range(GEOM['n_bar']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(bar_matrix[i][0],
                                                                                     bar_matrix[i][1], bar_matrix[i][2],
                                                                                     bar_matrix[i][3],
                                                                                     bar_matrix[i][4]))
                f.write('{}\n'.format('MIN MAX BAR RADIUS'))
                f.write('{:10.3f}\n'.format(GEOM['min_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['max_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['rho_min']))
                f.write('{}\n'.format(OPT['parameters']['smooth_max_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['smooth_max_param']))
                f.write('{}\n'.format(OPT['parameters']['penalization_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['penalization_param']))
                f.write('{}\n'.format('SCALING POINT'))
                if (OPT['options']['dv_scaling']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}\n'.format(FE['mesh_input']['box_dimensions'][0],
                                                    FE['mesh_input']['box_dimensions'][1]))
                f.write('{}\n'.format('PERIODIC OPTION'))
                if (OPT['periodic_design']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10d}{:10d}\n'.format(OPT['periodic_origin'][0], OPT['periodic_origin'][1]))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['period'][0], OPT['period'][1]))
                # Bound on bars and designable region
                f.write('{}\n'.format('BOUND REGION'))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['lbx'], OPT['lby']))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['ubx'], OPT['uby']))
        else:
            with open('ZDATA.txt', 'w') as f:
                f.write('TEST INPUT DATA OF BARS\n')
                f.write('{:5d}{:5d}{:5d}\n'.format(GEOM['initial_design']['point_matrix'].shape[0],
                                                   GEOM['initial_design']['bar_matrix'].shape[0], FE['dim']))
                for i in range(GEOM['n_point']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(point_matrix[i][0],
                                                                            point_matrix[i][1], point_matrix[i][2],
                                                                            point_matrix[i][3]))
                for i in range(GEOM['n_bar']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(bar_matrix[i][0],
                                                                                     bar_matrix[i][1], bar_matrix[i][2],
                                                                                     bar_matrix[i][3],
                                                                                     bar_matrix[i][4]))
                f.write('{}\n'.format('MIN MAX BAR RADIUS'))
                f.write('{:10.3f}\n'.format(GEOM['min_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['max_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['rho_min']))
                f.write('{}\n'.format(OPT['parameters']['smooth_max_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['smooth_max_param']))
                f.write('{}\n'.format(OPT['parameters']['penalization_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['penalization_param']))
                f.write('{}\n'.format('SCALING POINT'))
                if (OPT['options']['dv_scaling']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(FE['mesh_input']['box_dimensions'][0],
                                                            FE['mesh_input']['box_dimensions'][1],
                                                            FE['mesh_input']['box_dimensions'][2]))
                f.write('{}\n'.format('PERIODIC OPTION'))
                if (OPT['periodic_design']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['periodic_origin'][0], OPT['periodic_origin'][1],
                                                            OPT['periodic_origin'][2]))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['period'][0], OPT['period'][1], OPT['period'][2]))
                # Bound on bars and designable region
                f.write('{}\n'.format('BOUND REGION'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['lbx'], OPT['lby'], OPT['lbz']))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['ubx'], OPT['uby'], OPT['ubz']))
        print('this is nonlcon')
        submit_job_DFM(FE,OPT,GEOM)
    '''
    n_con = OPT['functions']['n_func'] - 1  # number of constraints
    g = np.zeros((n_con, 1))

    for i in range(0, n_con):
        g[i] = OPT['functions']['f'][i + 1]['value']
    g = g - OPT['functions']['constraint_limit']

    return g.flatten()


def nonlcongrad(FE, OPT, GEOM, dv):
    n_con = OPT['functions']['n_func'] - 1  # number of constraints
    gradg = np.zeros((OPT['n_dv'], n_con))

    for i in range(0, n_con):
        gradg[:, i] = OPT['functions']['f'][i + 1]['grad']

    return gradg.flatten()

def obj(FE, OPT, GEOM, dv):
    path_origin = os.path.join(GEOM['current_dir'], 'origin')
    #path_FDM = os.path.join(GEOM['current_dir'], 'design_sensitivity')
    #os.chdir(path_origin)
    OPT['dv_old'] = OPT['dv'].copy()
    OPT['dv'] = dv.copy()  # update the design
    # If different, update or perform the analysis
    if (OPT['dv'] != OPT['dv_old']).any():
        update_geom_from_dv(FE, OPT, GEOM)
        # print(GEOM['current_design']['point_matrix'])
        # print(GEOM['current_design']['bar_matrix'])
        point_matrix = GEOM['current_design']['point_matrix']
        bar_matrix = GEOM['current_design']['bar_matrix']
        if (os.path.exists(path_origin)):
            shutil.rmtree(path_origin)
            while (os.path.exists(path_origin)):
                os.system("wait")
        os.makedirs(path_origin)
        os.chdir(path_origin)
        if (FE['dim'] == 2):
            with open('ZDATA.txt', 'w') as f:
                f.write('TEST INPUT DATA OF BARS\n')
                f.write('{:5d}{:5d}{:5d}\n'.format(GEOM['current_design']['point_matrix'].shape[0],
                                                   GEOM['current_design']['bar_matrix'].shape[0], FE['dim']))
                for i in range(GEOM['n_point']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}\n'.format(point_matrix[i][0],
                                                                   point_matrix[i][1], point_matrix[i][2]))
                for i in range(GEOM['n_bar']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(bar_matrix[i][0],
                                                                                     bar_matrix[i][1], bar_matrix[i][2],
                                                                                     bar_matrix[i][3],
                                                                                     bar_matrix[i][4]))
                f.write('{}\n'.format('MIN MAX BAR RADIUS'))
                f.write('{:10.3f}\n'.format(GEOM['min_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['max_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['rho_min']))
                f.write('{}\n'.format(OPT['parameters']['smooth_max_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['smooth_max_param']))
                f.write('{}\n'.format(OPT['parameters']['penalization_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['penalization_param']))
                f.write('{}\n'.format('SCALING POINT'))
                if (OPT['options']['dv_scaling']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}\n'.format(FE['mesh_input']['box_dimensions'][0],
                                                    FE['mesh_input']['box_dimensions'][1]))
                f.write('{}\n'.format('PERIODIC OPTION'))
                if (OPT['periodic_design']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10d}{:10d}\n'.format(OPT['periodic_origin'][0], OPT['periodic_origin'][1]))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['period'][0], OPT['period'][1]))
                # Bound on bars and designable region
                f.write('{}\n'.format('BOUND REGION'))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['lbx'], OPT['lby']))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['ubx'], OPT['uby']))
        else:
            with open('ZDATA.txt', 'w') as f:
                f.write('TEST INPUT DATA OF BARS\n')
                f.write('{:5d}{:5d}{:5d}\n'.format(GEOM['initial_design']['point_matrix'].shape[0],
                                                   GEOM['initial_design']['bar_matrix'].shape[0], FE['dim']))
                for i in range(GEOM['n_point']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(point_matrix[i][0],
                                                                            point_matrix[i][1], point_matrix[i][2],
                                                                            point_matrix[i][3]))
                for i in range(GEOM['n_bar']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(bar_matrix[i][0],
                                                                                     bar_matrix[i][1], bar_matrix[i][2],
                                                                                     bar_matrix[i][3],
                                                                                     bar_matrix[i][4]))
                f.write('{}\n'.format('MIN MAX BAR RADIUS'))
                f.write('{:10.3f}\n'.format(GEOM['min_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['max_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['rho_min']))
                f.write('{}\n'.format(OPT['parameters']['smooth_max_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['smooth_max_param']))
                f.write('{}\n'.format(OPT['parameters']['penalization_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['penalization_param']))
                f.write('{}\n'.format('SCALING POINT'))
                if (OPT['options']['dv_scaling']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(FE['mesh_input']['box_dimensions'][0],
                                                            FE['mesh_input']['box_dimensions'][1],
                                                            FE['mesh_input']['box_dimensions'][2]))
                f.write('{}\n'.format('PERIODIC OPTION'))
                if (OPT['periodic_design']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['periodic_origin'][0], OPT['periodic_origin'][1],
                                                            OPT['periodic_origin'][2]))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['period'][0], OPT['period'][1], OPT['period'][2]))
                # Bound on bars and designable region
                f.write('{}\n'.format('BOUND REGION'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['lbx'], OPT['lby'], OPT['lbz']))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['ubx'], OPT['uby'], OPT['ubz']))
        print('this is obj')
        path_FDM = os.path.join(GEOM['current_dir'], 'design_sensitivity')
        if (os.path.exists(path_FDM)):
            shutil.rmtree(path_FDM)
            while (os.path.exists(path_FDM)):
                os.system("wait")
        os.chdir(GEOM['current_dir'])
        submit_job_DFM(FE,OPT,GEOM)

    #OPT['functions']['f'][0]['value'] = OPT['compliance']
    #OPT['functions']['f'][0]['grad'] = OPT['grad_compliance']
    #OPT['functions']['f'][1]['value'] = OPT['volume_fraction']
    #OPT["functions"]['f'][1]['grad'] = OPT['grad_volume_fraction']

    f = OPT['compliance'].flatten().copy()
    g = OPT['functions']['f'][0]['grad']
    return f, g

def obj_FDM(FE, OPT, GEOM, dv):
    OPT['dv_old'] = OPT['dv'].copy()  # save the previous design
    OPT['dv'] = dv.copy()  # update the design
    # If different, update or perform the analysis
    if (OPT['dv'] != OPT['dv_old']).any():
        update_geom_from_dv(FE, OPT, GEOM)
        # print(GEOM['current_design']['point_matrix'])
        # print(GEOM['current_design']['bar_matrix'])
        point_matrix = GEOM['current_design']['point_matrix']
        bar_matrix = GEOM['current_design']['bar_matrix']
        if (FE['dim'] == 2):
            with open('ZDATA.txt', 'w') as f:
                f.write('TEST INPUT DATA OF BARS\n')
                f.write('{:5d}{:5d}{:5d}\n'.format(GEOM['current_design']['point_matrix'].shape[0],
                                                   GEOM['current_design']['bar_matrix'].shape[0], FE['dim']))
                for i in range(GEOM['n_point']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}\n'.format(point_matrix[i][0],
                                                                   point_matrix[i][1], point_matrix[i][2]))
                for i in range(GEOM['n_bar']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(bar_matrix[i][0],
                                                                                     bar_matrix[i][1], bar_matrix[i][2],
                                                                                     bar_matrix[i][3],
                                                                                     bar_matrix[i][4]))
                f.write('{}\n'.format('MIN MAX BAR RADIUS'))
                f.write('{:10.3f}\n'.format(GEOM['min_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['max_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['rho_min']))
                f.write('{}\n'.format(OPT['parameters']['smooth_max_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['smooth_max_param']))
                f.write('{}\n'.format(OPT['parameters']['penalization_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['penalization_param']))
                f.write('{}\n'.format('SCALING POINT'))
                if (OPT['options']['dv_scaling']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}\n'.format(FE['mesh_input']['box_dimensions'][0],
                                                    FE['mesh_input']['box_dimensions'][1]))
                f.write('{}\n'.format('PERIODIC OPTION'))
                if (OPT['periodic_design']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10d}{:10d}\n'.format(OPT['periodic_origin'][0], OPT['periodic_origin'][1]))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['period'][0], OPT['period'][1]))
                # Bound on bars and designable region
                f.write('{}\n'.format('BOUND REGION'))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['lbx'], OPT['lby']))
                f.write('{:10.3f}{:10.3f}\n'.format(OPT['ubx'], OPT['uby']))
        else:
            with open('ZDATA.txt', 'w') as f:
                f.write('TEST INPUT DATA OF BARS\n')
                f.write('{:5d}{:5d}{:5d}\n'.format(GEOM['initial_design']['point_matrix'].shape[0],
                                                   GEOM['initial_design']['bar_matrix'].shape[0], FE['dim']))
                for i in range(GEOM['n_point']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(point_matrix[i][0],
                                                                            point_matrix[i][1], point_matrix[i][2],
                                                                            point_matrix[i][3]))
                for i in range(GEOM['n_bar']):
                    f.write('{:20.15f}{:20.15f}{:20.15f}{:20.15f}{:20.15f}\n'.format(bar_matrix[i][0],
                                                                                     bar_matrix[i][1], bar_matrix[i][2],
                                                                                     bar_matrix[i][3],
                                                                                     bar_matrix[i][4]))
                f.write('{}\n'.format('MIN MAX BAR RADIUS'))
                f.write('{:10.3f}\n'.format(GEOM['min_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['max_bar_radius']))
                f.write('{:10.3f}\n'.format(GEOM['rho_min']))
                f.write('{}\n'.format(OPT['parameters']['smooth_max_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['smooth_max_param']))
                f.write('{}\n'.format(OPT['parameters']['penalization_scheme']))
                f.write('{:10d}\n'.format(OPT['parameters']['penalization_param']))
                f.write('{}\n'.format('SCALING POINT'))
                if (OPT['options']['dv_scaling']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(FE['mesh_input']['box_dimensions'][0],
                                                            FE['mesh_input']['box_dimensions'][1],
                                                            FE['mesh_input']['box_dimensions'][2]))
                f.write('{}\n'.format('PERIODIC OPTION'))
                if (OPT['periodic_design']):
                    f.write('{:10s}\n'.format('         T'))
                else:
                    f.write('{:10s}\n'.format('         F'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['periodic_origin'][0], OPT['periodic_origin'][1],
                                                            OPT['periodic_origin'][2]))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['period'][0], OPT['period'][1], OPT['period'][2]))
                # Bound on bars and designable region
                f.write('{}\n'.format('BOUND REGION'))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['lbx'], OPT['lby'], OPT['lbz']))
                f.write('{:10.3f}{:10.3f}{:10.3f}\n'.format(OPT['ubx'], OPT['uby'], OPT['ubz']))
        process(FE, OPT, GEOM)

    #f = OPT['compliance'].flatten().copy()
    #g = OPT['grad_compliance'].copy()
    #return f, g

def create_design_sensitivity_path(ID):
    current_path = os.getcwd()
    idd = "%d" % (ID)
    if os.path.isdir(os.path.join(current_path, 'design_sensitivity', idd)):
        simulation_path = os.path.join(current_path, 'design_sensitivity', idd)
        warning = 'WARNING: SIMULATION ID %s EXISTED, OLD FILES & FOLDERS MAY BE OVERWRITTEN' % idd
        print(warning)
        warning_file_name = 'warnings.txt'
        output_file_path = os.path.join(simulation_path, warning_file_name)
        with open(output_file_path, 'w') as file:
            file.write(warning)
    else:
        simulation_path = os.path.join(current_path, 'design_sensitivity', idd)
        os.makedirs(simulation_path)
    return current_path, simulation_path

def create_design_sensitivity_dir(ID):
    current_dir = os.getcwd()
    idd = "%d" % (ID)
    simulation_dir = os.path.join(current_dir, 'design_sensitivity', idd)
    return current_dir, simulation_dir

def create_volume_sensitivity_path(ID):
    current_path = os.getcwd()
    idd = "%d" % (ID)
    if os.path.isdir(os.path.join(current_path, 'volume_sensitivity', idd)):
        simulation_path = os.path.join(current_path, 'volume_sensitivity', idd)
        warning = 'WARNING: SIMULATION ID %s EXISTED, OLD FILES & FOLDERS MAY BE OVERWRITTEN' % idd
        print(warning)
        warning_file_name = 'warnings.txt'
        output_file_path = os.path.join(simulation_path, warning_file_name)
        with open(output_file_path, 'w') as file:
            file.write(warning)
    else:
        simulation_path = os.path.join(current_path, 'volume_sensitivity', idd)
        os.makedirs(simulation_path)
    return current_path, simulation_path

def create_volume_sensitivity_dir(ID):
    current_dir = os.getcwd()
    idd = "%d" % (ID)
    simulation_dir = os.path.join(current_dir, 'volume_sensitivity', idd)
    return current_dir, simulation_dir

def submit_job_DFM(FE,OPT,GEOM):
    # the COST function with respect to the bar design variables.
    # Finitite diference sensitivities
    n_dv = OPT['n_dv']
    grad_theta_i = np.zeros((n_dv, 1))
    grad_vol_frac_i = np.zeros((n_dv, 1))
    fd_step = OPT['fd_step_size']
    # Checking error parameter
    max_error           = 0.0
    max_rel_error       = 0.0
    #
    dv_0 = OPT['dv'].copy()
    dv_i = OPT['dv'].copy()
    up_to_dv = n_dv

    # Removing directory
    #print(flag)
    path_origin = os.path.join(GEOM['current_dir'], 'origin')

    #path_FDM = os.path.join(GEOM['current_dir'], 'design_sensitivity')
   # Running simulation
    os.chdir(path_origin)
    with open('kill_by_pid', 'w') as f:
        f.write('Flag\n')
    obj_FDM(FE, OPT, GEOM, dv_0)
    process(FE, OPT, GEOM)
    #print(flag)
    if not (OPT['FDM']):
        flag = os.path.join(path_origin, 'kill_by_pid')
        while(os.path.exists(flag)):
            os.system("wait")#
    os.chdir(GEOM['current_dir'])
    if (OPT['FDM']):
        # Finite differences
        print('Writing data for finite difference sensitivities...')
        # Finite forward
        for i in range(0, up_to_dv):
            # print(i)
            current_path, simulation_path = create_design_sensitivity_path(i)
            os.chdir(simulation_path)
            # Preturb dv
            dv_i[i] = dv_0[i] + fd_step
            with open('kill_by_pid', 'w') as f:
                f.write('Flag\n')
            obj_FDM(FE, OPT, GEOM, dv_i)
            os.chdir(current_path)
            dv_i = dv_0.copy()
        # os.system("wait")
        # subprocess.run('wait')
        time.sleep(2)
        # Checking the model running completely or not
        # flag = os.path.join(GEOM['current_dir'], 'kill_by_pid')
        # print(flag)
        flag = os.path.join(path_origin, 'kill_by_pid')
        while (os.path.exists(flag)):
            os.system("wait")
        for i in range(0, up_to_dv):
            __, simulation_dir = create_design_sensitivity_dir(i)
            flag = os.path.join(simulation_dir, 'kill_by_pid')
            print(flag)
            while (os.path.exists(flag)):
                os.system("wait")
    #
    print('All runs complete.')
    # Extract the data
    os.chdir(path_origin)
    if (FE['dim'] == 3):
        theta_0, vol_frac, vol_frac_0 = extract_data_3D_origin(FE, OPT, GEOM)
        #theta_0, grad_theta_0, vol_frac, vol_frac_0, grad_vol_frac_0 = extract_data_3D_checking(FE, OPT, GEOM)
        #print(grad_theta_0)
        #export_image_3D()
    else:
        theta_0, grad_theta_0, vol_frac, vol_frac_0, grad_vol_frac_0 = extract_data_2D_checking(FE, OPT, GEOM)
        #export_image_2D()
    os.chdir(GEOM['current_dir'])
    if (OPT['FDM']):
        for i in range(0, up_to_dv):
            current_dir,simulation_dir = create_design_sensitivity_dir(i)
            #print(i)
            os.chdir(simulation_dir)
            #design sensitivity
            if (FE['dim'] == 3):
                theta_i, vol_frac_i = extract_data_3D_FDM(FE, OPT, GEOM)
                # export_image_3D()
            else:
                #theta_i, vol_frac_i = extract_data_2D_FDM(FE, OPT, GEOM)
                theta_i, vol_frac_i = extract_data_2D_FDM_checking(FE, OPT, GEOM)
            grad_theta_i[i] = (theta_i - theta_0)/fd_step
            grad_vol_frac_i[i] = (vol_frac_i - vol_frac_0)/fd_step
            os.chdir(current_dir)

    if (OPT['make_fd_check']):
    # Cheking abs. and rel. error
    # Saving all the arrays as column in txt file
        np.savetxt('design_sensitivity.csv', np.c_[grad_theta_i, grad_vol_frac_i], delimiter=',',
                   fmt=['%2.10f', '%2.10f'], header='grad_EA, grad_volume')
        pp = pprint.PrettyPrinter(width=41, compact=True)
        pp.pprint(grad_theta_i)
        pp.pprint(grad_vol_frac_i)
        #for i in range(0, up_to_dv):
            #error = grad_theta_0[i] - grad_theta_i[i]
            #if np.abs(error) > np.abs(max_error):
                #max_error = error
                #max_error_dv = i

            #rel_error = error / theta_0
            #if np.abs(rel_error) > np.abs(max_rel_error):
                #max_rel_error = rel_error
                #max_rel_error_dv = i

            #os.chdir(current_dir)
            # Checking Finite Different Method by figure

            #print('Max. ABSOLUTE error is:' )
            #print(max_error)
            #print('It occurs at:')
            #print('\tvariable:' + str(max_error_dv) )

            #print('Max. RELATIVE error is:' )
            #print(max_rel_error)
            #print('It occurs at:')
            #print('\tvariable:' + str(max_rel_error_dv) )

    if (OPT['check_cost_sens']):
        plt.figure(2)
        plot1,= plt.plot(grad_theta_i,linewidth=2, marker='d')
        plot2,= plt.plot(grad_theta_0, marker='+')
        plt.legend([plot1, plot2], ['fd', 'analytical'])
        plt.title('cost function')
        plt.xlabel('design variable z')
        plt.ylabel('dc/dz')
        plt.show()
        plt.savefig('check_cost_sens.png')

    if (OPT['check_cons_sens']):
        plt.figure(3)
        plot1,= plt.plot(grad_vol_frac_i,linewidth=2, marker='d')
        plot2,= plt.plot(grad_vol_frac_0, marker='+')
        plt.legend([plot1, plot2], ['fd', 'analytical'])
        plt.title('constraint function')
        plt.xlabel('design variable z')
        plt.ylabel('dv/dz')
        plt.show()
        plt.savefig('check_cons_sens.png')

    # == Using the adjoint analytical sensitivities or finite difference sensitivities to update the structure     

    OPT['functions']['f'][0]['value'] = theta_0
    OPT['functions']['f'][0]['grad'] = grad_theta_0
    OPT['functions']['f'][1]['value'] = vol_frac
    OPT['functions']['f'][1]['grad'] = grad_vol_frac_0


#extract_data_2D_origin(FE, OPT, GEOM)

#submit_job_DFM(FE,OPT,GEOM)

