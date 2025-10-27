% WORKING!! RanBP1 has been removed. Trying to solve the numerical
% instability in the right chromatin
% Parameters of the geometry
Ly = 19.1; % Length of the cell in the y-direction (um) 
% Subdomain parameters = chromatins
Cx = 2; % Width of the chromatins (um)
Cy = 9.5; % Length of the chromatins (um)
Dc = 11.5; % distance between the chromatins (um) ref=11.5
Lx = 24;

% Create a PDE model for a system of eleven equations.
model = createpde(8);

% Create the cell geometry
Cell = [4, 0, 0, Lx/2, Ly/2, 0]';
% Creat two ellipses geometry for the chromatins
DNA1 = [3, 4, Dc/2-Cx/2, Dc/2+Cx/2, Dc/2+Cx/2, Dc/2-Cx/2, Cy/2, Cy/2, -Cy/2, -Cy/2]';
DNA2 = [3, 4, -Dc/2-Cx/2, -Dc/2+Cx/2, -Dc/2+Cx/2, -Dc/2-Cx/2, Cy/2, Cy/2, -Cy/2, -Cy/2]';

% to enable concatenation
Cell = [Cell;zeros(length(DNA1) - length(Cell),1)];

geom = [Cell,DNA1,DNA2];
ns = char('Cell','DNA1','DNA2');
ns = ns';
sf = 'Cell + DNA1 + DNA2';
[dl, bt] = decsg(geom, sf, ns);

figure(1);
pdegplot(dl,"EdgeLabels","on","FaceLabels","on","VertexLabels", "on")
xlim([-1.5,1.5])
axis equal
%%
% Create a PDE model for a system of eleven equations.
model = createpde(8);
geometryFromEdges(model, dl);

% mesh= generateMesh(model, 'Hmin',0.5);
mesh = generateMesh(model,Hface={[1 2],0.2}, ...
                          Hmax=1,...
                          Hedge={[1 2 8 6 3 4 7 5], 0.2});
figure(2);
pdeplot(mesh)
% Parameters of the system
    %Concentrations in uM
GTP = 468; 
GDP = 4.5; 
Ran = 6.7;
RCC1 = 8.7;
importin = 4;
RG = 1; %RanGAP concentration in cytosol zone

    %Reaction rate
r1 = 74.4; % uM^-1 s^-1
r2 = 21.1; % s^-1
r3 = 0.65; % uM^-1 s^-1
r4 = 55; % s^-1
r5 = 102; % uM^-1 s^-1
r6 = 19; % s^-1
r7 = 11.4; % uM^-1 s^-1
r8 = 55; % s^-1
kcat = 10.6; % s^-1
kM = 0.7; % uM
kon = 0.3; % uM^-1 s^-1
koff = 0.0004; % s^-1
kon2 = 0.45; % uM^-1 s^-1
koff2 = 0.00045; % s^-1
    %Diffusion rate
Dr = 22; % um^2/s of Ran
Di = 14; % um^2/s of importin-B
Dp = 21.4; % um^2/s of RanBP1
D1 = 17.2; % um^2/s of RanGTP-RanBP1
D2 = 13; % um^2/s of RanGTP-importin-B
D3 = 12.2; % um^2/s of RanGTP-RanBP1-importin-B

% Specify the PDE coefficients in the toolbox format.
m = 0;
d = [1; 1; 1; 1; 1; 1; 1; 1];
    % IN CHROMATINS
c2 = [0; 0; 0; Dr; Dr; 0;  0; 0];
    function amatrix2 = a2coeffunction(location, state)
        n1 = 8;
        nr = numel(location.x);
            r1 = 74.4; % uM^-1 s^-1
            r2 = 21.1; % s^-1
            r3 = 0.65; % uM^-1 s^-1
            r4 = 55; % s^-1
            r5 = 102; % uM^-1 s^-1
            r6 = 19; % s^-1
            r7 = 11.4; % uM^-1 s^-1
            r8 = 55; % s^-1
            GTP = 468; 
            GDP = 4.5; 
        amatrix2(1, :) = (r4 + r6) * ones(1, nr);
        amatrix2(2, :) = (r7*GDP + r3*GTP) * ones(1, nr);
        amatrix2(3, :) = (r2 + r8) * ones(1, nr);
        amatrix2(4, :) = r5*state.u(6, :);
        amatrix2(5, :) = r1 * state.u(6, :);
        amatrix2(6, :) = r1*state.u(5,:)+r5*state.u(4,:);
        amatrix2(7, :) = zeros(1, nr);
        amatrix2(8, :) = zeros(1, nr);
    end
a2 = @(location, state) a2coeffunction(location, state);
f2 = @(location, state) [...
    r3 * GTP * state.u(2, :) + r5 * state.u(6, :) .* state.u(4, :); ... %u1
    r2 * state.u(3, :) + r6 * state.u(1, :); ... %u2
    r7 * GDP * state.u(2, :) + r1 * state.u(6, :) .* state.u(5, :); ... %u3
    r4 * state.u(1, :) ; ... %u4
    r8 * state.u(3, :); ... %u5
    r8 * state.u(3, :) + r4 * state.u(1, :); ... %u6
    zeros(1, size(state.u, 2)); ...  %u7 
    zeros(1, size(state.u, 2))]; %u9

% in cytosol
c1 = [0; 0; 0; Dr; Dr; 0; Di;D2];
    function amatrix1 = a1coeffunction(location, state)
        n1 = 8;
        nr = numel(location.x);
            kcat = 10.6; % s^-1
            kM = 0.7; % uM
            kcat2 = 10.8; % s^-1
            kM2 = 0.1; % uM
            kon = 0.3; % uM^-1 s^-1
            koff = 0.0004; % s^-1
            kon2 = 0.45; % uM^-1 s^-1
            koff2 = 0.00045; % s^-1
            kon3 = 0.3; % uM^-1 s^-1
            koff3 = 0.045; % s^-1
            rangap = 1; 
        amatrix1(1, :) = zeros(1, nr);
        amatrix1(2, :) = zeros(1, nr);
        amatrix1(3, :) = zeros(1, nr);
        amatrix1(4, :) = kon2 * state.u(7, :) + kcat*rangap*ones(1, nr)./(kM+state.u(4, :));
        amatrix1(5, :) = zeros(1, nr);
        amatrix1(6, :) = zeros(1, nr);
        amatrix1(7, :) = kon2 * state.u(4, :);
        amatrix1(8, :) = koff2*ones(1, nr);
    end
a1 = @(location, state) a1coeffunction(location, state);
f1 = @(location, state) [...
    zeros(1, size(state.u, 2)); ... %u1
    zeros(1, size(state.u, 2)); ... %u2
    zeros(1, size(state.u, 2)); ... %u3
    koff2*state.u(8, :); ... %u4
    kcat * RG * state.u(4, :)./(kM+state.u(4, :)); ... %u5
    zeros(1, size(state.u, 2)); ... %u6
    koff2*state.u(8, :);... %u7
    kon2*state.u(7, :).*state.u(4, :)];%u9
% in chromatins
specifyCoefficients(model, 'm', m, 'd', d, 'c', c2, 'a', a2, 'f', f2, 'Face', 2);
specifyCoefficients(model, 'm', m, 'd', d, 'c', c2, 'a', a2, 'f', f2, 'Face', 1);
% in cytosol
specifyCoefficients(model, 'm', m, 'd', d, 'c', c1, 'a', a1, 'f', f1, 'Face', 3);

% Apply Neumann conditions for all equations except u4 and u5
    qMatrix = ones (8, 8);  % Zero matrix of size 11x11
    gVector = zeros(8, 1);   % Zero vector of size 11x1
    
    % Set q(i,i) = 1 for u4 and u5
    qMatrix(4, 4) = 0;
    qMatrix(5, 5) = 0;

applyBoundaryCondition(model, 'Neumann', 'Edge', [1, 2, 3, 4, 5, 6, 7, 8], 'q', qMatrix, 'g', gVector, InternalBC=true);

% Define boundary conditions at the cortex, the default is Neumann = zero flux = Reflective boundary
% conditions at the cortex
applyBoundaryCondition(model,'Neumann','Edge',[9,10,11,12],"g",@(region, state)[0,0,0,0,0,0,0,0]);

% Define the initial condition
u0_cytosol = [0;0;0;0;Ran;0;importin;0]; % cytosole + spindles
u0_chromatin1 = [0;0;0;0;Ran;RCC1;0;0]; % chromatine 
setInitialConditions(model, u0_chromatin1, 'Face', [1 2]);
setInitialConditions(model, u0_cytosol, 'Face', 3); 

% Solve the system: linspace (start, end, number of steps)
tlist = linspace(0,0.9,3965); % Must be (0,1.1,4846) or (0,1,4406) or (0,0.9,3965) or 0,0.91,4010)
results = solvepde(model, tlist); 

% Plot the solution at the last time step
u = results.NodalSolution;
msh = results.Mesh;
%RCC1t = u(:, 6, end) + u(:, 1, end) + u(:, 2, end) + u(:, 3, end);
%importint = u(:, 7, end) + u(:, 8, end);
%Importin_RanGTP = u(:, 8, end);
%figure(1);
%pdeplot(msh, 'XYData', u(:, 4, end),'ColorMap','Turbo','Title','RanGTP');
%axis equal;
%figure(2);
%pdeplot(msh, 'XYData', u(:, 5, end),'ColorMap','Turbo','Title','RanGDP');
%axis equal;
%figure(3);
%pdeplot(msh, 'XYData', RCC1t,'ColorMap','Turbo','Title','Total amount of RCC1');
%axis equal;
figure(3);
pdeplot(msh, 'XYData', u(:, 7, end),'ColorMap','Turbo','Title','Ran-free Importin');
axis equal;
%figure(5);
%pdeplot(msh, 'XYData', importint,'ColorMap','Turbo','Title','Importin total');
%axis equal;
%figure(6);
%pdeplot(msh, 'XYData', Importin_RanGTP,'ColorMap','Turbo','Title','Importin-RanGTP');
%axis equal;