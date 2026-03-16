%% fdtd_cloak_main.m
%% 2D FDTD Simulation of Dispersive Electromagnetic Cloak
%% Implementation of: Yang et al., Applied Mathematics Letters 88 (2019) 171-178
%%
%% Author : Reza Marzban  (97206649)
%% Course : Numerical Electromagnetics - Dr. A.H. Shishe gar
%% Date   : June 22, 2019
%%
%% Description:
%%   Simulates a 2D cylindrical electromagnetic cloak using the FDTD method
%%   with UPML absorbing boundaries and TF/SF plane wave injection.
%%   The cloak material is modelled as a Drude dispersive medium.
%%
%% Usage:
%%   Simply run this script. Adjust the parameters in the PARAMETERS section
%%   below to reproduce different results from the paper.
%%
%% Key configurable parameters (see inline comments):
%%   frequency            - Centre frequency of Gaussian excitation  [Hz]
%%   length_AIR/width_AIR - Grid size of the air (problem) region   [cells]
%%   R1, R2               - Inner / outer cloak radii               [m]
%%   PML_layers           - Number of UPML absorbing layers
%%   dx, dy, dt           - Spatial and temporal step sizes
%%   TimeDuration         - Total number of time steps
%%   t0                   - Gaussian pulse time offset              [steps]
%%   plasmonicFrequency   - Drude plasma frequency                  [rad/s]
%%   full_width_at_tenth_of_maximum - Gaussian bandwidth            [Hz]
%%   TFSFBndryOffset      - TF/SF boundary offset fraction
%%   phiAngle             - Incident wave angle (paper definition)  [deg]
%%   vis_step             - Visualisation interval                  [steps]

clear all; close all; clc;

%% =========================================================================
%% PARAMETERS  (edit here to reproduce paper figures)
%% =========================================================================

% --- Physical constants ---------------------------------------------------
frequency   = 3e9;          % Centre frequency [Hz]  (line 9 in Readme)
c           = 3e8;          % Speed of light   [m/s]
lambda      = c / frequency;
mu_o        = 4*pi*1e-7;    % Permeability of free space [H/m]
eps_o       = 8.85e-12;     % Permittivity of free space [F/m]

% --- Problem space --------------------------------------------------------
length_AIR = 400;           % Grid cells in x  (line 15)
width_AIR  = 400;           % Grid cells in y  (line 16)

% --- Cloak geometry -------------------------------------------------------
R1 = 0.04;                  % Inner cloak radius [m]  (line 17)
R2 = 0.08;                  % Outer cloak radius [m]  (line 18)

% --- UPML -----------------------------------------------------------------
PML_layers = 16;            % Number of PML layers  (line 17-18 of Readme)

% --- Grid and time step ---------------------------------------------------
dx = lambda / 100;          % Spatial step x [m]  (line 25)
dy = lambda / 100;          % Spatial step y [m]  (line 26)
dt = 1.67e-12;              % Time step [s]        (line 27)

% --- Time stepping --------------------------------------------------------
TimeDuration = 1200;        % Total time steps  (line 32)
t0 = 50;                    % Gaussian pulse offset [steps]  (line 33)

% --- Drude model ----------------------------------------------------------
plasmonicFrequency = 1e10;  % Plasma frequency [rad/s]  (line 35)

% --- Gaussian bandwidth ---------------------------------------------------
full_width_at_tenth_of_maximum = 1e9;   % [Hz]  (line 37)
thow = full_width_at_tenth_of_maximum / (2*sqrt(2*log(10)));

% --- TF/SF ----------------------------------------------------------------
TFSFBndryOffset = 0.08;     % Offset fraction  (line 49)

% --- Incident angle -------------------------------------------------------
phiAngle = 45;              % Angle [deg] – paper phi definition  (line 69)

% --- Visualisation --------------------------------------------------------
vis_step = 15;              % Plot every vis_step half-steps  (line 719)

%% =========================================================================
%% INITIALISATION  (calls functions in src/)
%% =========================================================================

addpath('src');

% Derived geometry
kz     = 1;
sigmaz = 0;
g      = 1.3;
const  = g ^ (1/dx);
sigma0 = 1e-2;

lengthMAX = (2*PML_layers) + length_AIR;
widthMAX  = (2*PML_layers) + width_AIR;

% --- TF/SF boundary indices -----------------------------------------------
[i0, i1, j0, j1] = compute_tfsf_indices(lengthMAX, widthMAX, ...
                        PML_layers, length_AIR, TFSFBndryOffset);

% --- Incident wave angle --------------------------------------------------
phii   = (-90 + phiAngle) * pi / 180;
kinc   = [cos(phii); sin(phii)];
[iw, jw] = select_tfsf_corner(phii, i0, i1, j0, j1);

% --- Auxiliary 1-D FDTD for incident wave ---------------------------------
d           = dx;
S           = c * dt / d;
Nl          = (c / frequency) / d;
vp_phi      = [phii, d, S, Nl, 0.1];
vp_o        = [0,    d, S, Nl, 0.1];
vp_rat      = vp_o / vp_phi;
AuxFDTDSize = ceil((i1 - i0) * 1.414) + 1 + 4;
Einc  = zeros(1, AuxFDTDSize);
Hinc  = zeros(1, AuxFDTDSize);
Hincbc1 = 0;
Hincbc2 = 0;

% --- Cloak material coefficient matrices ----------------------------------
[A_1, A_2, A_3, B_1, B_2, B_3, F_1, F_2, F_3, ...
 a_1_Hx, a_2_Hx, a_3_Hx, b_1_Hx, b_2_Hx, b_3_Hx, d_1_Hx, d_2_Hx, ...
 e_1_Hy, e_2_Hy, e_3_Hy, f_1_Hy, f_2_Hy, f_3_Hy, g_1_Hy, g_2_Hy, ...
 wpm_2, PhiMat, epsiloneZ, mur_R, mur_Phi] = ...
    compute_cloak_coefficients(lengthMAX, widthMAX, R1, R2, dx, ...
                               plasmonicFrequency, sigma0, dt, mu_o);
C_1 = 1 / (mu_o * dt^2);
C_2 = 2 / (mu_o * dt^2);
C_3 = 1 / (mu_o * dt^2);

% --- UPML conductivity / stretching matrices ------------------------------
sigma = zeros(lengthMAX, widthMAX);
[kx_Hx, sigmax_Hx, ky_Bx, sigmay_Bx, ...
 ky_Hy, sigmay_Hy, kx_Hy, sigmax_Hy, ...
 kx_Dz, sigmax_Dz, ky_Ez, sigmay_Ez] = ...
    compute_upml_params(lengthMAX, widthMAX, PML_layers, ...
                        length_AIR, width_AIR, dx, dy, g, sigma0, sigma);

%% =========================================================================
%% FIELD INITIALISATION
%% =========================================================================

Bx_1 = zeros(lengthMAX+1, widthMAX);  Bx_2 = Bx_1;  Bx_3 = Bx_1;
By_1 = zeros(lengthMAX, widthMAX+1);  By_2 = By_1;   By_3 = zeros(lengthMAX+1, widthMAX);
Hx_1 = zeros(lengthMAX+1, widthMAX);  Hx_2 = Hx_1;  Hx_3 = Hx_1;
Hy_1 = zeros(lengthMAX, widthMAX+1);  Hy_2 = Hy_1;  Hy_3 = zeros(lengthMAX+1, widthMAX);
Dz_1 = zeros(lengthMAX, widthMAX);    Dz_2 = Dz_1;  Dz_3 = Dz_1;
Ez_1 = zeros(lengthMAX, widthMAX);    Ez_2 = Ez_1;  Ez_3 = Ez_1;

tH = 0; tE = 0; time = 0;

% --- First E excitation at time = 0.5 ------------------------------------
time = 0.5; tE = 1;
Einc(1,1) = cos(2*pi*frequency*(time-t0)*dt) * ...
            exp(-1 * (((time-t0)*dt) / (thow*dt))^2);

%% =========================================================================
%% MAIN FDTD LOOP
%% =========================================================================

flag = 1;
while time < TimeDuration

    time = time + 0.5;
    tH   = tH + 1;

    % --- Update Bx --------------------------------------------------------
    [Bx_2] = update_Bx(Bx_1, Ez_1, ky_Bx, dt, dy, ...
                        lengthMAX, widthMAX, R1, R2, dx, sigma, ...
                        i0, i1, j0, j1, iw, jw, kinc, Einc);

    % --- Update By --------------------------------------------------------
    [By_2] = update_By(By_1, Ez_1, dt, dx, ...
                       lengthMAX, widthMAX, R1, R2, dx, ...
                       i0, i1, j0, j1, iw, jw, kinc, Einc, phii);

    % --- Update Hx --------------------------------------------------------
    [Hx_2] = update_Hx(Hx_1, Hx_3, Hy_1, Hy_3, Bx_2, Bx_1, Bx_3, By_2, By_1, By_3, ...
                        b_1_Hx, b_2_Hx, b_3_Hx, d_1_Hx, d_2_Hx, ...
                        a_1_Hx, a_2_Hx, a_3_Hx, C_1, C_2, C_3, ...
                        kx_Hx, mu_o, lengthMAX, widthMAX, R1, R2, dx);

    % --- Update Hy --------------------------------------------------------
    [Hy_2] = update_Hy(Hy_1, Hy_3, Hx_1, Hx_3, By_2, By_1, By_3, Bx_2, Bx_1, Bx_3, ...
                        f_1_Hy, f_2_Hy, f_3_Hy, g_1_Hy, g_2_Hy, ...
                        e_1_Hy, e_2_Hy, e_3_Hy, C_1, C_2, C_3, ...
                        ky_Hy, kx_Hy, mu_o, lengthMAX, widthMAX, R1, R2, dx);

    % --- Update H incident ------------------------------------------------
    [Hinc, Hincbc1, Hincbc2] = update_Hinc(Hinc, Einc, Hincbc1, Hincbc2, ...
                                            tH, AuxFDTDSize, dt, vp_rat, mu_o, d);

    time = time + 0.5;
    tE   = tE + 1;

    % --- Update Dz --------------------------------------------------------
    [Dz_2] = update_Dz(Dz_1, Hy_2, Hx_2, kx_Dz, dt, dx, dy, ...
                        lengthMAX, widthMAX, R1, R2, dx, ...
                        i0, i1, j0, j1, iw, jw, kinc, Hinc, phii);

    % --- Update Ez --------------------------------------------------------
    [Ez_2] = update_Ez(Ez_1, Ez_3, Dz_2, Dz_1, Dz_3, ky_Ez, eps_o, dt, ...
                        lengthMAX, widthMAX, R1, R2, dx, wpm_2);

    % --- Update Einc ------------------------------------------------------
    [Einc] = update_Einc(Einc, Hinc, AuxFDTDSize, dt, vp_rat, eps_o, d, ...
                          frequency, time, t0, thow);

    % --- Shift field history ----------------------------------------------
    Bx_3 = Bx_1;  Bx_1 = Bx_2;
    By_3 = By_1;  By_1 = By_2;
    Hx_3 = Hx_1;  Hx_1 = Hx_2;
    Hy_3 = Hy_1;  Hy_1 = Hy_2;
    Dz_3 = Dz_1;  Dz_1 = Dz_2;
    Ez_3 = Ez_1;  Ez_1 = Ez_2;

    % --- Visualisation ----------------------------------------------------
    if mod(time + 0.5, vis_step) == 0
        plot_Ez_field(Ez_2, time, TimeDuration, i0, i1, j0, j1);
    end

    flag = flag + 1;
end
