function [Nodal_disp, Mode_freq] = FEA2D_Freq_Mollah(Node_coord, Elem_conn, Disp_node, C, rho, varargin)
% FEA2D_Freq_Mollah1
% -------------------------------------------------------------------------
% Part-2: Frequency analysis version of your 2D CPS4 LEFEA code.
%
% Interface required by project statement:
%   [Nodal_disp, Mode_freq] = FEA2D_Freq_Mollah1(Node_coord, Elem_conn, ...
%                                               Disp_node, C, rho)
%
% EXTRA (optional) argument:
%   scale_fac  -> visualization scale factor (like Abaqus)
%                 default = 0.015 (if not given)
%
% If the function is called with **no input arguments**, we run a built-in
% driver that:
%   * reads the Abaqus mesh "frequency2.inp"
%   * sets steel material properties (E, nu, rho)
%   * uses FREE plate boundary conditions (Disp_node = [])
%   * computes and plots the first 10 non-rigid modes.
%
% Outputs:
%   Nodal_disp : N x 2 x nmodes  (mass-normalized mode shapes)
%                Nodal_disp(:,1,k) = Ux of mode k
%                Nodal_disp(:,2,k) = Uy of mode k
%   Mode_freq  : nmodes x 1  frequencies (Hz) of those modes
%
% All helper subfunctions are included below.
% -------------------------------------------------------------------------

% =====================================================================
% DRIVER MODE (no inputs) so the professor can just "Run" this file
% =====================================================================
if nargin == 0
    clc; close all;
    fprintf('--- FEA2D_Freq_Mollah1: built-in driver (Abaqus plate with hole) ---\n');

    % 1) Read Abaqus CPS4 mesh
    meshFile = 'cps4FullIntegration.inp';
    fprintf('Reading mesh from "%s" ...\n', meshFile);
    [Node_coord, Elem_conn] = read_abaqus_CPS4_mesh(meshFile);

    fprintf('\n--- Mesh summary from %s ---\n', meshFile);
    fprintf('  Number of nodes   (after remap) : %d\n', size(Node_coord,1));
    fprintf('  Number of elements(CPS4 only)   : %d\n', size(Elem_conn,1));

    showN = min(5,size(Node_coord,1));
    showE = min(5,size(Elem_conn,1));
    fprintf('\n  First %d nodal coordinates [x y]:\n', showN);
    disp(Node_coord(1:showN,:));
    fprintf('  First %d element connectivities [n1 n2 n3 n4]:\n', showE);
    disp(Elem_conn(1:showE,:));

    % 2) Material props
    E   = 200e9;  nu = 0.3;  rho = 7850;
    C   = zeros(6);
    C(1,1) = E/(1-nu^2);  C(1,2) = nu*E/(1-nu^2);
    C(2,1) = C(1,2);      C(2,2) = C(1,1);
    C(4,4) = E/(2*(1+nu));

    % 3) Free plate
    Disp_node = [];

    % 4) visualization scale
    scale_fac = 0.1;

    % 5) call solver
    [Nodal_disp, Mode_freq] = FEA2D_Freq_Mollah9(Node_coord, Elem_conn, ...
                                                 Disp_node, C, rho, scale_fac);
    %{
    % supress this block if you don't want to print large arry which can not hold in command window
    % ---------- OPTIONAL: print Nodal_disp(:,:,mode_to_print) -------------
    doPrintNodalDisp = true;   
    mode_to_print    = 10;     % change to 3, 7, etc., as you like

    if doPrintNodalDisp
        sz = size(Nodal_disp);
        fprintf('\nNodal_disp size = [%d  %d  %d]\n', sz(1), sz(2), sz(3));

        if mode_to_print > sz(3)
            fprintf('Requested mode %d exceeds number of stored modes (%d).\n', ...
                    mode_to_print, sz(3));
        else
            Usel  = Nodal_disp(:,:,mode_to_print);
            nShow = min(10, size(Usel,1));
            fprintf('Nodal_disp(:,:, %d) [first %d nodes]:\n', ...
                    mode_to_print, nShow);
            disp(Usel(1:nShow,:));
        end
    end
    % ----------------------------------------------------------------------
    %}

    % Print first 10 mode frequencies
    fprintf('\nFirst %d non-rigid modes (MATLAB) and their frequencies:\n', ...
            numel(Mode_freq));
    for k = 1:numel(Mode_freq)
        fprintf('  Matlab Mode %2d : %12.4f Hz\n', k, Mode_freq(k));
    end

    % DO NOT clear Nodal_disp / Mode_freq here
    % Make sure this top-level call doesn't return big arrays
    Nodal_disp = [];   % so ans = [] when you press Run
    Mode_freq  = [];
    return;
end


% =====================================================================
% REAL SOLVER (called with inputs, same style as Part-1 LEFEA_Mollah)
% =====================================================================

if nargin < 5
    error('FEA2D_Freq_Mollah1: need at least 5 input arguments.');
end

% optional visualization scale factor
if nargin >= 6
    scale_fac = varargin{1};
else
    scale_fac = 0.15;  % default if not supplied
end

% ----- basic sizes -----
N   = size(Node_coord,1);   % nodes
Ne  = size(Elem_conn,1);    % elements
nd  = 2;                    % dof per node (Ux, Uy)
neq = nd * N;               % total DOFs

% ----- plane-stress material sub-matrix (3x3) -----
if size(C,1) == 6
    D2 = C([1 2 4],[1 2 4]);   % [sxx syy txy] = D2 * [exx eyy gxy]
else
    D2 = C;                    % already 3x3
end

% ----- assemble global stiffness K and consistent mass M -----
K     = zeros(neq,neq);
Mglob = zeros(neq,neq);

[w,xi] = gauss2x2();          % same quadrature as in LEFEA_Mollah

for e = 1:Ne
    nodes = Elem_conn(e,:);        % [n1 n2 n3 n4]
    Xe    = Node_coord(nodes,:);   % 4 x 2
    edofs = node2dofs(nodes);      % 1 x 8

    ke = zeros(8,8);
    me = zeros(8,8);

    % 2x2 Gauss integration
    for i = 1:2
        for j = 1:2
            eta = xi(i);  psi = xi(j);

            % B and detJ use EXACTLY the same formulation as in Part-1
            [B, detJ] = Bmatrix_Q4(eta, psi, Xe);   % 3x8

            % Q4 shape functions for consistent mass
            [Nsh, ~, ~] = shape_Q4(eta,psi);       % 1x4
            Nmat = [ Nsh(1) 0      Nsh(2) 0      Nsh(3) 0      Nsh(4) 0;
                     0      Nsh(1) 0      Nsh(2) 0      Nsh(3) 0      Nsh(4) ];

            wgt = w(i)*w(j);

            % element stiffness
            ke = ke + (B.' * D2 * B) * detJ * wgt;

            % element consistent mass (thickness = 1)
            me = me + rho * (Nmat.' * Nmat) * detJ * wgt;
        end
    end

    % assemble into global matrices
    K(edofs, edofs)     = K(edofs, edofs)     + ke;
    Mglob(edofs, edofs) = Mglob(edofs, edofs) + me;
end

% ----- apply displacement BCs: mark fixed & free DOFs -----
isFix = false(neq,1);
if ~isempty(Disp_node)
    for r = 1:size(Disp_node,1)
        n   = Disp_node(r,1);
        dof = Disp_node(r,2);       % 1 = Ux, 2 = Uy
        g   = (n-1)*nd + dof;       % global dof index
        isFix(g) = true;
    end
end
free = find(~isFix);                % free dofs

Kff = K(free, free);
Mff = Mglob(free, free);

% ----- solve generalized eigenproblem Kff * phi = lambda * Mff * phi -----
[Phi_ff, Lambda] = eig(Kff, Mff);
lambda_all = diag(Lambda);          % lambda = omega^2

% sort eigenvalues
[lambda_sorted, idx_sort] = sort(lambda_all, 'ascend');
omega_all = sqrt(lambda_sorted);    % rad/s

% remove rigid-body modes (near zero frequency)
tol = 1e-6 * max(omega_all);
keep = find(omega_all > tol);

nmodes = min(10, numel(keep));      % first 10 non-rigid
Mode_freq = omega_all(keep(1:nmodes)) / (2*pi);  % Hz

% ----- build full, MASS-NORMALIZED mode shapes & pack into Nodal_disp -----
Nodal_disp = zeros(N, 2, nmodes);

for k = 1:nmodes
    % index of eigenvector (in sorted order)
    col_sorted = keep(k);
    col        = idx_sort(col_sorted);

    v_ff = Phi_ff(:, col);          % eigenvector from eig(Kff, Mff)

    % --- mass-normalize:  φᵀ Mff φ = 1  ---
    m_modal = v_ff' * Mff * v_ff;
    v_ff = v_ff / sqrt(m_modal);

    % expand to full vector (fixed DOFs = 0)
    v_full       = zeros(neq,1);
    v_full(free) = v_ff;

    Ux = v_full(1:2:end);
    Uy = v_full(2:2:end);

    % store mass-normalized mode shape
    Nodal_disp(:,1,k) = Ux;
    Nodal_disp(:,2,k) = Uy;

    %(adding to make it looks like abaqus) after you have Ux, Uy (mass-normalized) for a mode:
    % expand to full vector (fixed DOFs = 0)
    v_full       = zeros(neq,1);
    v_full(free) = v_ff;
    
    Ux = v_full(1:2:end);
    Uy = v_full(2:2:end);
    
    % ----- enforce a consistent sign convention -----
    % choose reference node as the node with maximum y-coordinate (top edge)
    [~, refNode] = max(Node_coord(:,2));
    if Uy(refNode) > 0
        Ux = -Ux;
        Uy = -Uy;
    end

    % now store mass-normalized, sign-consistent mode shape
    Nodal_disp(:,1,k) = Ux;
    Nodal_disp(:,2,k) = Uy;

    %upto this point to looks like abaqus

    % ---- plot this mode with user-defined scale factor ----
    plot_mode_shape(Node_coord, Elem_conn, Ux, Uy, k, Mode_freq(k), scale_fac);
end

end   % =============== end main function ==========================


% =================================================================
% Helper functions – same style / notation as LEFEA_Mollah.m
% =================================================================

function edofs = node2dofs(nodes)
% Map [n1 n2 n3 n4] -> [u1x u1y u2x u2y u3x u3y u4x u4y]
edofs = reshape([2*nodes-1; 2*nodes],1,8);
end

function [w,xi] = gauss2x2()
xi = [-1 1]/sqrt(3);
w  = [1 1];
end

function [N, dN_deta, dN_dpsi] = shape_Q4(eta,psi)
% Bilinear Q4 shape functions + derivatives
N1 = 0.25*(1-eta)*(1-psi);
N2 = 0.25*(1+eta)*(1-psi);
N3 = 0.25*(1+eta)*(1+psi);
N4 = 0.25*(1-eta)*(1+psi);
N  = [N1 N2 N3 N4];

dN_deta = 0.25*[-(1-psi),  (1-psi),  (1+psi), -(1+psi)];
dN_dpsi = 0.25*[-(1-eta), -(1+eta),  (1+eta),  (1-eta)];
end

function [B, detJ] = Bmatrix_Q4(eta,psi,Xe)
% Same formulation as in your static code.
[~, dN_deta, dN_dpsi] = shape_Q4(eta,psi);
GN   = [dN_deta; dN_dpsi];  % 2x4
J    = GN * Xe;             % 2x2
detJ = det(J);
if detJ <= 0
  error('Negative/zero detJ in Bmatrix_Q4: element has non-CCW or bad node order.');
end

dN_dxy = J \ GN;            % 2x4

B = [ dN_dxy(1,1) 0            dN_dxy(1,2) 0            dN_dxy(1,3) 0            dN_dxy(1,4) 0;
      0            dN_dxy(2,1) 0            dN_dxy(2,2) 0            dN_dxy(2,3) 0            dN_dxy(2,4);
      dN_dxy(2,1) dN_dxy(1,1) dN_dxy(2,2) dN_dxy(1,2) dN_dxy(2,3) dN_dxy(1,3) dN_dxy(2,4) dN_dxy(1,4) ];
end
%{
function plot_mode_shape(Node_coord, Elem_conn, Ux, Uy, mode_id, freq_Hz, scale_fac)
% Overlay undeformed & deformed mesh for a mode.
% scale_fac is a direct multiplier on displacement, similar to Abaqus.

def = Node_coord + scale_fac * [Ux Uy];

figure; hold on; axis equal; grid on; box on;
for e = 1:size(Elem_conn,1)
    nn = Elem_conn(e,:);
    rr = [nn nn(1)];
    plot(Node_coord(rr,1), Node_coord(rr,2),'k-','LineWidth',1.0);
    plot(def(rr,1),        def(rr,2),       'r-','LineWidth',1.5);
end
xlabel('x'); ylabel('y');
title(sprintf('Mode %d, f = %.2f Hz, scale = %.3g', mode_id, freq_Hz, scale_fac));
legend('undeformed','mode shape');
end
%}

function plot_mode_shape(Node_coord, Elem_conn, Ux, Uy, mode_id, freq_Hz, scale_fac)
% Plot Abaqus-like contour of displacement magnitude on the deformed mesh,
% with undeformed outline overlaid.
%
% Node_coord : N x 2 original coordinates
% Elem_conn  : M x 4 connectivity (CPS4-style)
% Ux, Uy     : N x 1 mode-shape displacements (mass-normalized)
% mode_id    : mode number (1,2,...)
% freq_Hz    : modal frequency
% scale_fac  : deformation scale factor (like Abaqus)

% --- 1. Deformed coordinates ---
def = Node_coord + scale_fac * [Ux Uy];

% --- 2. Displacement magnitude at each node ---
Umag = sqrt(Ux.^2 + Uy.^2);

% --- 3. Plot deformed colored mesh ---
figure; hold on; axis equal; grid on; box on;

% Deformed mesh with contour coloring
patch('Faces',    Elem_conn, ...
      'Vertices', def, ...
      'FaceVertexCData', Umag, ...   % color = |U|
      'FaceColor','interp', ...      % interpolate colors over element
      'EdgeColor',[0.3 0.3 0.3]);    % light gray edges

% --- 4. Overlay undeformed outline ---
for e = 1:size(Elem_conn,1)
    nn   = Elem_conn(e,:);
    ring = [nn nn(1)];
    plot(Node_coord(ring,1), Node_coord(ring,2), ...
         'k-', 'LineWidth', 0.7);    % undeformed edges in black
end

% --- 5. Colormap / colorbar / labels ---
colormap jet;                        % similar to Abaqus default
cb = colorbar;
ylabel(cb,'|U| magnitude','Interpreter','none');

xlabel('x'); ylabel('y');
title(sprintf('Mode %d, f = %.2f Hz, scale = %.3g', ...
              mode_id, freq_Hz, scale_fac));

legend({'deformed (colored by |U|)','undeformed outline'}, ...
       'Location','bestoutside');

end


% =================================================================
% Mesh reader subfunction (inside same file)
% =================================================================
function [Node_coord, Elem_conn] = read_abaqus_CPS4_mesh(fname)
% Simple reader for *NODE and *ELEMENT, TYPE=CPS4 from an Abaqus .inp.
% Assumes:
%   node line   : id, x, y, z
%   element line: id, n1, n2, n3, n4
%
% Robust against comment / blank / weird lines in these blocks.
% Also:
%   * keeps Abaqus IDs, then remaps to a compact 1..N numbering
%   * reorients any CPS4 whose detJ at the center is negative (CW -> CCW)

fid = fopen(fname,'r');
if fid < 0
    error('Cannot open %s', fname);
end

Node_coord_raw = [];
Elem_conn_raw  = [];

mode = 'none';

while true
    t = fgetl(fid);
    if ~ischar(t), break; end
    t = strtrim(t);

    % skip empty lines
    if isempty(t)
        continue;
    end

    % skip comment lines starting with '**'
    if numel(t) >= 2 && strcmp(t(1:2),'**')
        mode = 'none';
        continue;
    end

    % section headers start with '*'
    if t(1) == '*'
        tUp = upper(t);
        if startsWith(tUp,'*NODE')
            mode = 'node';
        elseif startsWith(tUp,'*ELEMENT') && contains(tUp,'CPS4')
            mode = 'elem';
        else
            mode = 'none';
        end
        continue;
    end

    switch mode
        case 'node'
            % expect: id, x, y, (z)
            vals = sscanf(t,'%f,');
            if numel(vals) < 3
                continue;
            end
            id = vals(1);
            x  = vals(2);
            y  = vals(3);

            if id > size(Node_coord_raw,1)
                Node_coord_raw(id,1:2) = [x y];
            else
                Node_coord_raw(id,:)   = [x y];
            end

        case 'elem'
            % expect: id, n1, n2, n3, n4
            vals = sscanf(t,'%f,');
            if numel(vals) < 5
                continue;
            end
            id = vals(1);
            n1 = vals(2); n2 = vals(3);
            n3 = vals(4); n4 = vals(5);
            if id > size(Elem_conn_raw,1)
                Elem_conn_raw(id,1:4) = [n1 n2 n3 n4];
            else
                Elem_conn_raw(id,:)   = [n1 n2 n3 n4];
            end
    end
end

fclose(fid);

% Remove any unused element rows
Elem_conn_raw = Elem_conn_raw(any(Elem_conn_raw,2),:);

% Collect node IDs actually used by CPS4s
usedNodeIDs = unique(Elem_conn_raw(:));
usedNodeIDs(usedNodeIDs == 0) = [];

% Build mapping: oldID -> newID (1..N_used)
maxID = max(usedNodeIDs);
idMap = zeros(maxID,1);
idMap(usedNodeIDs) = 1:numel(usedNodeIDs);

% Build compact Node_coord and remapped Elem_conn
Node_coord = zeros(numel(usedNodeIDs),2);
for k = 1:numel(usedNodeIDs)
    oldID = usedNodeIDs(k);
    Node_coord(k,:) = Node_coord_raw(oldID,1:2);
end

Elem_conn = Elem_conn_raw;
Elem_conn = reshape(idMap(Elem_conn(:)), size(Elem_conn));

% Fix orientation if any elem has negative detJ at the center
for e = 1:size(Elem_conn,1)
    nodes = Elem_conn(e,:);
    Xe    = Node_coord(nodes,:);

    % Compute detJ at (eta,psi) = (0,0) WITHOUT calling Bmatrix_Q4
    [~, dN_deta, dN_dpsi] = shape_Q4(0,0);
    GN   = [dN_deta; dN_dpsi];
    J    = GN * Xe;
    detJ = det(J);

    if detJ < 0
        % flip to CCW: keep node 1, reverse the rest
        Elem_conn(e,:) = [nodes(1) nodes(4) nodes(3) nodes(2)];
    end
end

end
