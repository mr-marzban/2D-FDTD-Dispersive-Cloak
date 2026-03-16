%% Reza Marzban 97206649
%% Numerical ElectroMagnetics Dr A.H.Shishe gar
%% Course project 6.22.22019

%% 2D FDTD + UPML + TF / SF
%% BOLD TEXT* Notes :: E at half integer time intervals and H at integer time intervals.
clear all,close all,clc;
%% Fundamental constants
frequency = 3e9;%centeral frequency
c = 3e8;%speed of light
lambda = c/frequency;
mu_o = 4*pi*1e-7;%permieability
eps_o = 8.85e-12;%permitivity
%% Dimension of the problem space
length_AIR = 400;
width_AIR = 400;
% radios [m]
R1 = 0.04;
R2 = 0.08;

%% Dimension of the computational space
PML_layers = 16;
lengthMAX = (2*PML_layers) + length_AIR;
widthMAX = (2*PML_layers) + width_AIR;
dx = lambda/ 100;
dy = lambda/ 100;
dt =1.67e-12;%dx /((sqrt(2)*c));%1.67e-12;% 
tH = 0; % Time index for H
tE = 0; % Time index for E
time = 0; % Current time in units of dt
%% time duration*
TimeDuration = 1200;
t0 = 50;
%% plasmonicFrequency *
plasmonicFrequency = 1e10;
%% full_width_at_tenth_of_maximum
full_width_at_tenth_of_maximum = 1e9;
thow = full_width_at_tenth_of_maximum/(2*sqrt(2*log(10)));
kz = 1;
sigmaz = 0;
g = 1.3;
const = g ^ (1/dx);
sigma0 = 1e-2;
EzData = zeros(lengthMAX,widthMAX,TimeDuration - 1);
%% TF / SF settings
% TF / SF boundary location
% TFSFBndryOffset : Fraction of ROWS_AIR / COLS_AIR. Offset from problem
% space - UPML boundary
TFSFBndryOffset = 0.08;
offset = lengthMAX * TFSFBndryOffset;
if(offset - round(offset) > 0)
    i0 = round(offset) + 0.5;
else
    i0 = round(offset) - 0.5;
end
% (i0,j0) is the left - bottom point of the TF / SF region
% i1 - i0 = dimension of TF / SF region              --------------(i1,j1)
%                                                   |              |
%                                                   |              |
%                                                   |              |
%                                                   |              |
%                                                   |              |
%                                            (i0,j0) --------------
i1 = PML_layers + i0 + (length_AIR - 2 * i0);
i0 = PML_layers + i0;
j0 = i0;
j1 = i1;
%% Wave angle
phiAngle = 45;%incident angle 
phii = ( -90+phiAngle) * pi / 180;%-90 + phiAngle to mach with the paper's phi defenition

%% Incident wave vector (unit vector)
kinc = [cos(phii) ; sin(phii)];
% Select the TF / SF boundary coordinate that the incident wave first
% strikes : (iw,jw)
phideg = phii * 180 / pi;
if(phideg > 0 && phideg <= 90)
    iw = i0;
    jw = j0;
elseif (phideg >= 90 && phideg < 180)
    iw = i1;
    jw = j0;
elseif (phideg >= 180 && phideg < 270)
    iw = i1;
    jw = j1;
else
    iw = i0;
    jw = j1;
end

%% Incident wave generation
% Use d = dx, dt = dt from the 2D FDTD for the auxiliary one dimensional
% incident wave FDTD
d = dx;
% Courant stability criterion
S = c * dt / d;
Nl = (c / frequency) / d;
vp_phi = [phii,d,S,Nl,0.1];
vp_o = [0,d,S,Nl,0.1];
vp_rat = vp_o / vp_phi;
% The direction of the auxiliary 1D FDTD axis depends on wave angle. Its
% length is maximum when wave angle = 45 degrees. For a square TF region.
% The number of E points on the diagonal = number of points on on side of
% TF / SF boundary. Add 4 to this, 2 on either end
AuxFDTDSize = ceil( (i1 - i0) * 1.414 ) + 1 + 4;
% At time = 0, (tH = 1,tE = 0)
Einc = zeros(1,AuxFDTDSize);
Hinc = zeros(1,AuxFDTDSize);
Hincbc1 = 0;
Hincbc2 = 0;

%% --------------------------------------------------------------------------
%% Constituve parameter matrices
sigmax_Hx = zeros(lengthMAX + 1,widthMAX);
kx_Hx = ones(lengthMAX + 1,widthMAX);
sigmay_Bx = zeros(lengthMAX + 1,widthMAX);
ky_Bx = ones(lengthMAX + 1,widthMAX);
ky_Hy = ones(lengthMAX,widthMAX + 1);
sigmay_Hy = zeros(lengthMAX,widthMAX + 1);
kx_Hy = ones(lengthMAX,widthMAX + 1);
sigmax_Hy = zeros(lengthMAX,widthMAX + 1);
kx_Dz = ones(lengthMAX,widthMAX);
sigmax_Dz = zeros(lengthMAX,widthMAX);
ky_Ez = ones(lengthMAX,widthMAX);
sigmay_Ez = ones(lengthMAX,widthMAX);
epsiloneR = ones (lengthMAX,widthMAX);
epsilonePhi =ones(lengthMAX,widthMAX);
epsiloneZ  = ones(lengthMAX,widthMAX);
mur_R = ones (lengthMAX,widthMAX);
mur_Phi =ones (lengthMAX,widthMAX);
mur_Z = ones (lengthMAX,widthMAX);
sigma = zeros(lengthMAX,widthMAX);
F_3 = ones(lengthMAX,widthMAX);
F_2 = ones(lengthMAX,widthMAX);
F_1= ones(lengthMAX,widthMAX);
B_3= ones(lengthMAX,widthMAX);
B_2 = ones(lengthMAX,widthMAX);
B_1 = ones(lengthMAX,widthMAX);
A_3 = ones(lengthMAX,widthMAX);
A_2 = ones(lengthMAX,widthMAX);
A_1 = ones(lengthMAX,widthMAX);
g_2_Hy = zeros(lengthMAX,widthMAX); 
g_1_Hy = zeros(lengthMAX,widthMAX);
f_3_Hy = zeros(lengthMAX,widthMAX);
f_2_Hy = zeros(lengthMAX,widthMAX);
f_1_Hy = zeros(lengthMAX,widthMAX);
e_3_Hy = zeros(lengthMAX,widthMAX);
e_2_Hy = zeros(lengthMAX,widthMAX);
e_1_Hy = zeros(lengthMAX,widthMAX);
d_2_Hx = zeros(lengthMAX,widthMAX);
d_1_Hx = zeros(lengthMAX,widthMAX);
b_3_Hx = zeros(lengthMAX,widthMAX);
b_2_Hx = zeros(lengthMAX,widthMAX);
b_1_Hx = zeros(lengthMAX,widthMAX);
a_3_Hx = zeros(lengthMAX,widthMAX);
a_2_Hx = zeros(lengthMAX,widthMAX);
a_1_Hx = zeros(lengthMAX,widthMAX);
PhiMat  = zeros(lengthMAX,widthMAX);
wpm_2 = zeros(lengthMAX,widthMAX);
%% cloaking area parameters
C_3 = 1/(mu_o*(dt^2));
C_2 = 2/(mu_o*(dt^2));
C_1 = 1/(mu_o*(dt^2));
for row = 1 : lengthMAX
    for col = 1 : widthMAX
  
    
        %% cylinder clocking object
                     if((row-(lengthMAX/2))^2 + (col-(widthMAX/2))^2 <=(R2/dx)^2 &&...
                     (row-(lengthMAX/2))^2 + (col-(widthMAX/2))^2 > (R1/dx)^2)
                      PhiMat(row,col)  = -acot(((col-(widthMAX/2))/(row-(widthMAX/2))));        
                      phi = PhiMat(row,col)  ;                      
                      mur_R(row,col) = ((sqrt((row-lengthMAX/2)^2 ...
                          + (col-widthMAX/2)^2))-(R1/dx))/(sqrt((row-lengthMAX/2)^2 ...
                          + (col-widthMAX/2)^2));
                      mur_Phi(row,col) = 1/mur_R(row,col);
                      epsiloneZ(row,col) = ((((R2/dx)/((R2/dx)-(R1/dx)))^2)*(sqrt((row-lengthMAX/2)^2 ...
                          + (col-widthMAX/2)^2)-(R1/dx)))/(sqrt((row-lengthMAX/2)^2 ...
                          + (col-widthMAX/2)^2));
                      wpm_2(row,col) =(1-mur_R(row,col)).*plasmonicFrequency^2;%.*((2*pi*frequency)^2);
                     
                    F_3(row,col) = (((sin(phi).^2)+(mur_Phi(row,col).*(cos(phi).^2)))./(dt^2))+(((wpm_2(row,col)).*sin(phi).^2)/4)-((sigma0*cos(phi).^2)/(2*dt));
                    F_2(row,col) = ((2*sin(phi)^2+(2.*mur_Phi(row,col).*cos(phi)^2))./(dt^2))-(((wpm_2(row,col)).*sin(phi)^2)/2);
                    F_1(row,col) = ((sin(phi)^2+(mur_Phi(row,col).*cos(phi)^2))./(dt^2))+(((wpm_2(row,col)).*sin(phi)^2)/4)+((sigma0*cos(phi).^2)/(2*dt));
                   
                    B_3(row,col) = sin(phi)*cos(phi)*(((1-mur_Phi(row,col))./(dt^2))+((wpm_2(row,col))./4))+((sigma0*cos(phi)*sin(phi))/(2*dt));
                    B_2(row,col) = sin(phi)*cos(phi)*((((2-2*mur_Phi(row,col))./(dt^2))-((wpm_2(row,col))./2)));
                    B_1(row,col) = sin(phi)*cos(phi)*((((1-mur_Phi(row,col))./(dt^2))+((wpm_2(row,col))./4)))-((sigma0*cos(phi)*sin(phi))/(2*dt));
                    
                    A_3(row,col) = (((mur_Phi(row,col).*(sin(phi)^2))+cos(phi)^2)/(dt^2))+(((wpm_2(row,col)).*(cos(phi)^2))/4)-((sigma0*sin(phi).^2)/(2*dt));
                    A_2(row,col) = (((2.*mur_Phi(row,col).*(sin(phi)^2)+2*cos(phi)^2))/(dt^2))-(((wpm_2(row,col)).*(cos(phi)^2))/2);
                    A_1(row,col) = (((mur_Phi(row,col).*(sin(phi)^2))+(cos(phi)^2))/(dt^2))+(((wpm_2(row,col)).*(cos(phi)^2))/4)+((sigma0*sin(phi).^2)/(2*dt));
                   
                    g_2_Hy(row,col) = B_3(row,col)-((A_3(row,col).*B_1(row,col))./A_1(row,col));
                    g_1_Hy(row,col) = B_2(row,col)-(A_2(row,col).*B_1(row,col)./A_1(row,col));
                    
                    f_3_Hy(row,col)= F_3(row,col)-(B_3(row,col).*B_1(row,col)./A_1(row,col));
                    f_2_Hy(row,col) = F_2(row,col)-(B_1(row,col).*B_2(row,col)./A_1(row,col));
                    f_1_Hy(row,col) = F_1(row,col)-(B_1(row,col).*B_1(row,col)./A_1(row,col));
                    
                    e_3_Hy(row,col) = (B_1(row,col)*C_3./A_1(row,col));
                    e_2_Hy(row,col) = (B_1(row,col).*C_2./A_1(row,col));
                    e_1_Hy(row,col) = (B_1(row,col).*C_1./A_1(row,col));
                    
                    d_2_Hx(row,col) = B_3(row,col)-(B_1(row,col).*F_3(row,col)./F_1(row,col));
                    d_1_Hx(row,col) = B_2(row,col)-(B_1(row,col).*F_2(row,col)./F_1(row,col));
                    
                    b_3_Hx(row,col) = A_3(row,col)-(B_1(row,col).*B_3(row,col)./F_1(row,col));
                    b_2_Hx(row,col) = A_2(row,col)-(B_1(row,col).*B_2(row,col)./F_1(row,col));
                    b_1_Hx(row,col) = A_1(row,col)-(B_1(row,col).*B_1(row,col)./F_1(row,col));
                    
                    a_3_Hx(row,col) = B_1(row,col).*C_3./F_1(row,col);
                    a_2_Hx(row,col) = B_1(row,col).*C_2./F_1(row,col);
                    a_1_Hx(row,col) = B_1(row,col).*C_1./F_1(row,col);
       
                    %sigma(row,col) = 1e-3;optinal /uncomment if you want
                    %to add loss effect of the object
                     else
                       PhiMat(row,col)  = atan(((col-(widthMAX/2))/(row-(widthMAX/2))));
                       phi = PhiMat(row,col)  ; 
                      end
                
                    
                   
                    
        
        end
    end




%% Calculate parameter matrices
% kx_Hx,sigmax_Hx,ky_Bx,sigmay_Bx,ky_Hy,sigmay_Hy,
% kx_Hy,sigmax_Hy,kx_Dz,sigmax_Dz,ky_Ez,sigmay_Ez
%--------------------------------------------------------------------------

%% Calculate kx_Hx and sigmax_Hx
for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX
        if col > PML_layers && col <= widthMAX - PML_layers
        sigmax_Hx(row,col) = 0;
        kx_Hx(row,col) = 1;
        % Inside the problem space
        if(row >= PML_layers + 1 && row <= PML_layers + length_AIR + 1)
        % Interface condition
        sigmax_Hx(row,col) = ( sigma(row,col) + sigma(row - 1,col) )/ 2;
        end
        elseif col <= PML_layers
        x = (PML_layers - col) * dx + dx/2;
        sigmax_Hx(row,col) = (const^x)*sigma0;
        kx_Hx(row,col) = const^x;
        else
        x = (col - PML_layers - width_AIR - 1) * dx + dx/2 ;
        sigmax_Hx(row,col) = (const^x)*sigma0;
        kx_Hx(row,col) = const^x;
        end
    end
end

%% Calculate ky_Bx and sigmay_Bx
for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX
            if row <= PML_layers + 1
            y = (PML_layers + 1 - row) * dy;
            sigmay_Bx(row,col) = (const^y)*sigma0;
            ky_Bx(row,col) = const^y;
            elseif row >= PML_layers + length_AIR + 1
            y = (row - PML_layers - length_AIR - 1) * dy;
            sigmay_Bx(row,col) = (const^y)*sigma0;
            ky_Bx(row,col) = const^y;
            else
            sigmay_Bx(row,col) = 0;
            ky_Bx(row,col) = 1;

            %% Inside the problem space
             if(col >= PML_layers + 1 && col <= PML_layers + width_AIR)
              
            %% Interface condition
              sigmay_Bx(row,col) = ( sigma(row,col) + sigma(row - 1,col) )/ 2;
             end
            end
    end
end

%% Calculate ky_Hy and sigmay_Hy
for row = 1 : lengthMAX
    for col = 1 : widthMAX + 1
        if row <= PML_layers
        y = (PML_layers - row)*dy + dy/2;
        sigmay_Hy(row,col) = (const^y)*sigma0;
        ky_Hy(row,col) = const^y;
        elseif row >= PML_layers + length_AIR + 1
        y = (row - PML_layers - length_AIR - 1)*dy + dy/2;
        sigmay_Hy(row,col) = (const^y)*sigma0;
        ky_Hy(row,col) = const^y;
        else
        sigmay_Hy(row,col) = 0;
        ky_Hy(row,col) = 1;
        % Inside the problem space
        if(col >= PML_layers + 1 && col <= PML_layers + width_AIR + 1)
        % Interface condition
        sigmay_Hy(row,col) = ( sigma(row,col) + sigma(row,col - 1) )/ 2;
        end
        end
    end
end

%% Calculate kx_Hy and sigmax_Hy
for row = 1 : lengthMAX
    for col = 1 : widthMAX + 1
        if col <= PML_layers + 1
        x = (PML_layers + 1 - col) * dx;
        sigmax_Hy(row,col) = (const^x)*sigma0;
        kx_Hy(row,col) = const^x;
        elseif col >= PML_layers + width_AIR + 1
            x = (col - PML_layers - width_AIR - 1) * dx;
        sigmax_Hy(row,col) = (const^x)*sigma0;
        kx_Hy(row,col) = const^x;
        else
        sigmax_Hy(row,col) = 0;
        kx_Hy(row,col) = 1;
        % Inside the problem space
        if(row >= PML_layers + 1 && row <= PML_layers + length_AIR)
        % Interface condition
        sigmax_Hy(row,col) = ( sigma(row,col) + sigma(row,col - 1) )/ 2;
        end
        end
    end
end

%% Calculate the kx_Dz and sigmax_Dz
for row = 1 : lengthMAX
    for col = 1 : widthMAX
            if col > PML_layers && col <= widthMAX - PML_layers
            sigmax_Dz(row,col) = 0;
            kx_Dz(row,col) = 1;
            if(row >= PML_layers + 1 && row <= PML_layers + length_AIR)
            % Interface condition
            sigmax_Dz(row,col) = sigma(row,col);
            end
        elseif col <= PML_layers
            x = (PML_layers - col) * dx + dx/2;
            sigmax_Dz(row,col) = (const^x)*sigma0;
            kx_Dz(row,col) = const^x;
        else
            x = (col - PML_layers - width_AIR - 1) * dx + dx/2 ;
            sigmax_Dz(row,col) = (const^x)*sigma0;
            kx_Dz(row,col) = const^x;
        end
    end
end

%% Calculate ky_Ez and sigmay_Ez
for row = 1 : lengthMAX
    for col = 1 : widthMAX
        if row <= PML_layers
            y = (PML_layers - row)*dy + dy/2;
            sigmay_Ez(row,col) = (const^y)*sigma0;
            ky_Ez(row,col) = const^y;
        elseif row >= PML_layers + length_AIR + 1
            y = (row - PML_layers - length_AIR - 1)*dy + dy/2;
            sigmay_Ez(row,col) = (const^y)*sigma0;
            ky_Ez(row,col) = const^y;
        else
            sigmay_Ez(row,col) = 0;
            ky_Ez(row,col) = 1;
        if(col >= PML_layers + 1 && col <= PML_layers + width_AIR)
        % Interface condition
        sigmay_Ez(row,col) = sigma(row,col);
        end
     end
  end
end
%%  Iteration of update equations 
% Bx_1 --> previous Bx (i.e. n - 1) And Bx_2 --> current Bx (i.e. n)

%% Initialisation of Hx,Hy,Bx,By,Dz,Ez at time = 0 (tH = 1,tE = 0)
time = 0;
tH = 1;
Bx_1 = zeros(lengthMAX+1,widthMAX);
Hx_1 = zeros(lengthMAX+1,widthMAX);
By_1 = zeros(lengthMAX,widthMAX+1);
Hy_1 = zeros(lengthMAX,widthMAX+1);
Ez_1 = zeros(lengthMAX,widthMAX);
Ez_3 = zeros(lengthMAX,widthMAX);
Dz_3 = zeros(lengthMAX,widthMAX);
Dz_1 = zeros(lengthMAX,widthMAX);
Bx_2 = zeros(lengthMAX+1,widthMAX);
Hx_2 = zeros(lengthMAX+1,widthMAX);
By_2 = zeros(lengthMAX,widthMAX+1);
Hy_2 = zeros(lengthMAX,widthMAX+1);
Ez_2 = zeros(lengthMAX,widthMAX);
Dz_2 = zeros(lengthMAX,widthMAX);
Bx_3 = zeros(lengthMAX+1,widthMAX);
By_3 = zeros(lengthMAX+1,widthMAX);
Hx_3 = zeros(lengthMAX+1,widthMAX);
Hy_3 = zeros(lengthMAX+1,widthMAX);
%% Excitation of Ez at time = 0.5 (tE = 1)
time = 0.5;
tE = 1;
Einc(1,1) =cos(2 * pi * frequency * (time-t0) * dt)*exp((-1)*(((time-t0) * dt)/(thow*dt)) ^ 2);
% plot(timemat*1e9,Eincmat)
EzData(:,:,tE) = Ez_2;
%% Main FDTD 
flag = 1;
while time < TimeDuration
time = time + 0.5;
tH = tH + 1;
timemat(1,flag)=time*dt;
Eincmat(1,flag)=Einc(1,1);
flag =flag+1;
%% Calculate Bx
% Bx|n require Einc|n - 0.5
for row = 1 : lengthMAX + 1
    for col = 1 : widthMAX  
        if(((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <= ((R2/dx)^2) )&&...
                     ((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 > ((R1/dx)^2)))
        C1 = 1;
        C2 = dt/1;
        else
        C1 = 1;
        C2 = dt/(ky_Bx(row,col));
        end
        if row == 1
        dEz = -1*Ez_1(row,col);
        elseif row == lengthMAX + 1
        dEz = Ez_1(row-1,col) - 0;
        else
        dEz = Ez_1(row - 1,col) - Ez_1(row,col);
        end
        cc1 = 0;
        cc2 = 0;
        % Consistency condition
        if(row == lengthMAX - j1 + 0.5 && col >= i0 + 0.5 && col <= i1 + 0.5)
        ip = col - 0.5;
        jp = j1;
        rp = [ip - iw ; jp - jw];
        D = kinc' * rp;
        m0 = 3 + floor(D);
        m1 = m0 + 1;
        E0 = Einc(1,m0);
        E1 = Einc(1,m1);
        Ep = (E0 - E1) * (D - floor(D)) + E0;
        cc1 = - (C2 / dy) * Ep;
        elseif(row == lengthMAX - j0 + 1.5 && col >= i0 + 0.5 && col <= i1 +0.5)
        ip = col - 0.5;
        jp = j0;
        rp = [ip - iw ; jp - jw];
        D = kinc' * rp;
        m0 = 3 + floor(D);
        m1 = m0 + 1;
        E0 = Einc(1,m0);
        E1 = Einc(1,m1);
        Ep = (E0 - E1) * (D - floor(D)) + E0;
        cc2 = + (C2 / dy) * Ep;
        end
        if((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <=(R1/dx))
            Bx_2(row,col)  = 0;
               else
        Bx_2(row,col) = C1* Bx_1(row,col) - (C2/dy) * (dEz) + cc1 + cc2;
        end
    end
end


%% Calculate By 
for row = 1 : lengthMAX
    for col = 1 : widthMAX + 1
        if(((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <= ((R2/dx)^2) )&&...
                     ((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 >((R1/dx)^2)))
        C1 = 1;
        C2 = dt/1;
        else
        C1 = 1;
        C2 = dt; 
        end
        if col == 1
        dEz = Ez_1(row,col);
        elseif col == widthMAX + 1
        dEz = -1*Ez_1(row,col - 1);
        else
        dEz = Ez_1(row,col) - Ez_1(row,col - 1);
        end
        cc1 = 0;
        cc2 = 0;
        % Consistency conditions
        % col = i0 + 0.5 corresponds to Bx / Hx at i0 - 0.5
        if (col == i0 + 0.5 && row >= lengthMAX - j1 + 0.5 && row <= lengthMAX- j0 + 0.5)
        ip = i0;
        jp = lengthMAX - row + 0.5;
        rp = [ip - iw ; jp - jw];
        D = kinc' * rp;
        m0 = 3 + floor(D );
        m1 = m0 + 1;
        E0 = Einc(1,m0);
        E1 = Einc(1,m1);
        Ep = (E0 - E1) * (D - floor(D)) + E0;
        cc1 = - (C2 / dx) * Ep;
        elseif (col == i1 + 1.5 && row >= lengthMAX - j1 + 1.5 && row <=lengthMAX - j0 + 0.5)
        ip = i1;
        jp = lengthMAX - row + 0.5;
        rp = [ip - iw ; jp - jw];
        D = kinc' * rp;
        m0 = 3 + floor(D);
        m1 = m0 + 1;
        E0 = Einc(1,m0);
        E1 = Einc(1,m1);
        Ep = (E0 - E1) * (D - floor(D)) + E0;
        cc2 = + (C2 / dx) * Ep;
        end
        
        By_2(row,col) = C1 * By_1(row,col) + (C2/dx) * dEz + cc1 + cc2;
     
    end
end


%% Calculate Hx
for row = 1:lengthMAX + 1
     for col = 1:widthMAX    
       if(((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <=((R2/dx)^2) )&&...
                     ((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 > ((R1/dx)^2)))
              Hx_2(row,col) = (b_2_Hx(row,col)./b_1_Hx(row,col))*Hx_1(row,col)...
                  -(b_3_Hx(row,col)./b_1_Hx(row,col))*Hx_3(row,col)...
                  +(d_1_Hx(row,col)./b_1_Hx(row,col))*Hy_1(row,col)...
                  -(d_2_Hx(row,col)./b_1_Hx(row,col))*Hy_3(row,col)...
                  +(C_1./b_1_Hx(row,col))*Bx_2(row,col)...
                  -(C_2./b_1_Hx(row,col))*Bx_1(row,col)...                 
                  +(C_3./b_1_Hx(row,col))*Bx_3(row,col)...           
                  -(a_1_Hx(row,col)./b_1_Hx(row,col))*By_2(row,col)...
                  +(a_2_Hx(row,col)./b_1_Hx(row,col))*By_1(row,col)...
                  -(a_3_Hx(row,col)./b_1_Hx(row,col))*By_3(row,col);
             
             elseif((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <=(R1/dx))
            Hx_2(row,col)  = 0;
               else
            C1 = (kx_Hx(row,col))/(mu_o);
            C2 = (-1*kx_Hx(row,col))/(mu_o );
            C3 = -1;
            Hx_2(row,col) = C1 * Bx_2(row,col) + C2 * Bx_1(row,col) - (C3 *Hx_1(row,col));
          end
    end
end

%% Calculate Hy
for row = 1 : lengthMAX
        for col = 1:widthMAX + 1        
              if(((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <= ((R2/dx)^2) )&&...
                     ((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 > ((R1/dx)^2)))
              Hy_2(row,col) = (f_2_Hy(row,col)/f_1_Hy(row,col))*Hy_1(row,col)...
                  -(f_3_Hy(row,col)./f_1_Hy(row,col))*Hy_3(row,col)...           
                  +(g_1_Hy(row,col)./f_1_Hy(row,col))*Hx_1(row,col)...
                  -(g_2_Hy(row,col)./f_1_Hy(row,col))*Hx_3(row,col)...
                  +(C_1./f_1_Hy(row,col))*By_2(row,col)...
                  -(C_2./f_1_Hy(row,col))*By_1(row,col)...
                  +(C_3./f_1_Hy(row,col))*By_3(row,col)...
                  -(e_1_Hy(row,col)./f_1_Hy(row,col))*Bx_2(row,col)...
                  +(e_2_Hy(row,col)./f_1_Hy(row,col))*Bx_1(row,col)...
                  -(e_3_Hy(row,col)./f_1_Hy(row,col))*Bx_3(row,col);
%              
               else
                C1 = (ky_Hy(row,col))/(mu_o*kx_Hy(row,col));
                C2 = ( -1*ky_Hy(row,col))/(mu_o*kx_Hy(row,col));
                C3 = -1;        
                Hy_2(row,col) = C1*By_2(row,col) + C2*By_1(row,col) -C3*Hy_1(row,col);
               end
       end
end

%% Update H incident  at time = n (tH = n + 1)
for i = 1 : AuxFDTDSize - 1
     Hinc(1,i) = Hinc(1,i) + ((dt / vp_rat) / (mu_o * d )) *...
    (Einc(1,i) - Einc(1,i + 1));
end
%% Analytical absorbing boundary condition at the end of the auxiliary 1D incident field FDTD
if(tH <= 2)
    Hinc(1,AuxFDTDSize) = 0;
if(tH == 1)
    Hincbc1 = Hinc(1,AuxFDTDSize - 1);
else
    Hincbc2 = Hinc(1,AuxFDTDSize - 1);
end
else
    if(mod(tH,2))
    Hinc(1,AuxFDTDSize) = Hincbc1;
    Hincbc1 = Hinc(1,AuxFDTDSize - 1);
    else
    Hinc(1,AuxFDTDSize) = Hincbc2;
    Hincbc2 = Hinc(1,AuxFDTDSize - 1);
    end
end
time = time + 0.5;
tE = tE + 1;

%% Calculate Dz
for row = 1:lengthMAX
    for col = 1:widthMAX
            C1 = dt/(kx_Dz(row,col));
            C2 = 1;
            dHy = Hy_2(row,col+1) - Hy_2(row,col);
            dHx = Hx_2(row,col) - Hx_2(row+1,col);      
            Dz_2(row,col) = (C1/dy)*dHy - (C1/dx)*dHx + C2*Dz_1(row,col);
            % Consistency condition
            cc1 = 0;
            cc2 = 0;
            cc3 = 0;
            cc4 = 0;
            if(col == i0 + 0.5 && row >= lengthMAX - j1 + 0.5 ...
                   && row <= lengthMAX- j0 + 0.5)
            ip = i0 - 0.5;
            jp = lengthMAX - row + 0.5;
            rp = [ip - iw ; jp - jw];
            D = kinc' * rp;
            m0 = 1 + floor(D + 1.5);
            m1 = m0 + 1;
            H0 = Hinc(1,m0);
            H1 = Hinc(1,m1);
            Hp = (H0 - H1) * (D + 1.5 - floor(D + 1.5)) + H0;
            cc1 = - (C1 / dx) * Hp * (-cos(phii));
            elseif(col == i1 + 0.5 && row >= lengthMAX - j1 + 0.5 && row <=lengthMAX - j0 + 0.5)
            ip = i1 + 1.5;
            jp = lengthMAX - row + 0.5;
            rp = [ip - iw ; jp - jw];
            D = kinc' * rp;
            m0 = 1 + floor(D + 1.5);
            m1 = m0 + 1;
            H0 = Hinc(1,m0);
            H1 = Hinc(1,m1);
            Hp = (H0 - H1) * (D + 1.5 - floor(D + 1.5)) + H0;
            cc2 = + (C1 / dx) * Hp * (-cos(phii));
            elseif(row == lengthMAX - j1 + 0.5 && col >= i0 + 0.5 && col <= i1 +0.5)
            ip = col - 0.5;
            jp = j1 + 0.5;
            rp = [ip - iw ; jp - jw];
            D = kinc' * rp;
            m0 = 1 + floor(D + 1.5);
            m1 = m0 + 1;
            H0 = Hinc(1,m0);
            H1 = Hinc(1,m1);
            Hp = (H0 - H1) * (D + 1.5 - floor(D + 1.5)) + H0;
            cc3 = - (C1 / dy) * Hp * (sin(phii));
            elseif(row == lengthMAX - j0 + 0.5 && col >= i0 + 0.5 && col <= i1+ 0.5)
            ip = col - 0.5;
            jp = j0 - 0.5;
            rp = [ip - iw ; jp - jw];
            D = kinc' * rp;
            m0 = 1 + floor(D + 1.5);
            m1 = m0 + 1;
            H0 = Hinc(1,m0);
            H1 = Hinc(1,m1);
            Hp = (H0 - H1) * (D + 1.5 - floor(D + 1.5)) + H0;
            cc3 = + (C1 / dy) * Hp * (sin(phii));
            end
             if((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <= ((R1/dx)^2))
                 Dz_2(row,col) =0;
             else
                Dz_2(row,col) = Dz_2(row,col) + cc1 + cc2 + cc3 + cc4;
             end
    end
end
%% Calculate Ez
for row = 1 :lengthMAX
    for col = 1:widthMAX
            if((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <(R2/dx)^2 &&...
                (row-lengthMAX/2)^2 + (col-widthMAX/2)^2 > (R1/dx)^2)
            C1_EZ = 1/((dt^2)*(eps_o));
            C2_EZ = 2/((dt^2)*(eps_o));
            C3_EZ = 1/((dt^2)*(eps_o));
            C4_EZ = (2/(dt^2))-((wpm_2(row,col))/2);
            C5_EZ = (1/(dt^2))+((wpm_2(row,col))/4);
            C6_EZ = ((wpm_2(row,col))/4)+(1/(dt^2));
            Ez_2(row,col) = (C1_EZ/C6_EZ)*Dz_2(row,col)-(C2_EZ/C6_EZ)*Dz_1(row,col)...
               +(C3_EZ/C6_EZ)*Dz_3(row,col)+(C4_EZ/C6_EZ)*Ez_1(row,col)...
               -(C5_EZ/C6_EZ)*Ez_3(row,col);
                 
           elseif((row-lengthMAX/2)^2 + (col-widthMAX/2)^2 <=((R1/dx)^2))
             Ez_2(row,col) =0;
         
           else
            C1_EZ_normal = 1;
            C2_EZ_normal = 1/(ky_Ez(row,col));
            C3_EZ_normal = ( - 1 )/(ky_Ez(row,col)); 
             Ez_2(row,col) = C1_EZ_normal*Ez_1(row,col) + (C2_EZ_normal/eps_o)*Dz_2(row,col) +...
            (C3_EZ_normal/eps_o)*Dz_1(row,col);
    
           end    
    end
end
% %% Store Ez values at all time
% EzData(:,:,tE) = Ez_2;
%% Update Einc at time = n + 0.5 (tE = n + 1)
for i = 2 : AuxFDTDSize
    Einc(1,i) = Einc(1,i) + ((dt / vp_rat) / (eps_o * d)) * ...
    (Hinc(1,i -1) - Hinc(1,i));
end
%% Incient wave excitation
Einc(1,1) = cos(2 * pi * frequency * (time-t0) * dt)*exp((-1/2)*(((time-t0) * dt)/(thow*dt))^ 2);

%% Update FDTD Parameters
Bx_3 = Bx_1;
Bx_1 = Bx_2;

By_3 = By_1;
By_1 = By_2;

Hx_3 = Hx_1;
Hx_1 = Hx_2;

Hy_3 = Hy_1;
Hy_1 = Hy_2;

Dz_3 = Dz_1;
Dz_1 = Dz_2;

Ez_3 = Ez_1;
Ez_1 = Ez_2;
%% visualisation 
      if (mod(time+.5,15) == 0)

        pcolor(Ez_2);
        shading interp;
        caxis([-1 1]);
        axis image;
        colorbar;
        colormap('jet');
        title([num2str(time- 0.5),'th step of E_{z}(x,y)/','(Total Steps)',num2str(TimeDuration)], 'FontSize',18, 'FontName', 'Arial', 'FontWeight', 'Bold');
        xlabel('x, [step]', 'FontSize',18, 'FontName', 'Arial', 'FontWeight', 'Bold');
        ylabel('y, [step]', 'FontSize',18, 'FontName', 'Arial', 'FontWeight', 'Bold');
        colormap('jet');
        hold on
        line([i0,i1],[j0,j0]);
        line([i0,i1],[j1,j1]);
        line([i1,i1],[j0,j1]);
        line([i0,i0],[j0,j1]);
        drawnow
     end
 end