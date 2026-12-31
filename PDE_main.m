clc;% Clear the Command Window.
clear;% Clear the workspace.
close all;% Close all figure windows.
% Set mesh and element parameters.
tic
h=0.25;
k = 2/h;
nel = 3;% Three nodes per triangle, one shape function and one degree of freedom per node.
Lx = 1;% Half-width of the domain; the x boundaries are -Lx and Lx.
Ly = 1;% Half-height of the domain; the y boundaries are -Ly and Ly.
N = k;% Number of mesh subdivisions along each axis.
paint(N);
numelx = N;% Number of subdivisions in x.
numely = N;% Number of subdivisions in y.
hx = 2*Lx/numelx;% Cell width in x.
hy = 2*Ly/numely;% Cell height in y.
numel = numelx*numely*2;% Number of triangular elements: two triangles per rectangular cell.
numnodx = numelx + 1;% Number of nodes along x.
numnody = numely + 1;% Number of nodes along y.
numnod = numnodx*numnody;% Total number of nodes.
coordx = linspace(-Lx,Lx,numnodx)';% Equally spaced x coordinates.
coordy = linspace(-Ly,Ly,numnody)';% Equally spaced y coordinates.
[X,Y] = meshgrid(coordx,coordy);% Build the grid; X and Y give the coordinates at each grid point.
X = X';Y = Y';coord = [X(:) Y(:)];% Flatten the coordinate grids into a table with one row per node.
connect = connect_mat1(numnodx,numnody,nel);% Element connectivity: counterclockwise global node (basis function) indices.
ebcdof = unique([1 numnodx numnodx*numely+1:numnodx*numely+numnodx numnodx+1:numnodx:numnodx*(numely-1)+1 2*numnodx:numnodx:numely*numnodx]); % Indices of nodes on the Dirichlet boundaries.
bigk = sparse(numnod,numnod); % Global stiffness matrix, including the reaction term.
fext = sparse(numnod,1);% Global load vector.
% Assemble the element matrices and load vectors into the global system.
for e = 1:numel % Loop over elements, as in a one-dimensional assembly.
    ke = elemstiff2d(e,nel,hx,hy,coord,connect);% Compute the element stiffness matrix.
    fe = elemforce2d(e,nel,hx,hy,coord,connect);% Compute the element load vector.
    sctr = connect(e,:);
    bigk(sctr,sctr) = bigk(sctr,sctr) + ke;
    fext(sctr) = fext(sctr) + fe;
end
u_b=[];
for i=1:length(ebcdof)
    u_b=[u_b,exp(sum(coord(ebcdof(i),:)))];
end
ebcval = u_b; % Prescribed nodal values on the Dirichlet boundary.
bound2=[2:2:2*(numnodx-1)];
for i=1:numnodx-1
    S = hx*hy/2;
    a=bound2(i);
    nodes=connect(a,:);
    xe = coord(nodes,:); % Coordinates of the element nodes.
    c1 = xe(2,1)*xe(3,2)-xe(3,1)*xe(2,2);
    c2 = xe(3,1)*xe(1,2)-xe(1,1)*xe(3,2);
    c3 = xe(1,1)*xe(2,2)-xe(2,1)*xe(1,2);
    x1 = xe(2,2) - xe(3,2);x2 = xe(3,2) - xe(1,2);x3 = xe(1,2) - xe(2,2);
    y1 = xe(3,1) - xe(2,1);y2 = xe(1,1) - xe(3,1);y3 = xe(2,1) - xe(1,1);
    L1 = @(x,y) 1/(2*S)*(c1+x1*x+y1*y);
    L2 = @(x,y) 1/(2*S)*(c2+x2*x+y2*y);
    L3 = @(x,y) 1/(2*S)*(c3+x3*x+y3*y);
    t=[0 -0.538469310106 0.538469310106 -0.906179845939 0.906179845939];
    A=[0.56888888889 0.478628670499 0.478628670499 0.236926885056 0.236926885056];
    F=@(x) -exp(x-1);
    x=(xe(3,1)-xe(2,1))/2*t+(xe(3,1)+xe(2,1))/2;
    f1=(L2(x,-1).*F(x))*A'*(xe(3,1)-xe(2,1))/2;
    f2=(L3(x,-1).*F(x))*A'*(xe(3,1)-xe(2,1))/2;
    fext(nodes(2)) = fext(nodes(2)) + f1;
    fext(nodes(3)) = fext(nodes(3)) + f2;
end
% Apply the Dirichlet boundary conditions.
for i = 1:length(ebcdof)
    n = ebcdof(i);
    bigk(n,:) = 0;
    bigk(n,n) = 1;
    fext(n) = ebcval(i);
end
% Solve the assembled system; the direct backslash solve is active.
u_coeff=bigk\fext;
% u_coeff = cg(bigk,fext,zeros(numnod,1),1e-50);% The coefficients are the finite element values at the corresponding nodes.
u_cal = u_coeff;
u_cal_re = reshape(u_coeff,numnodx,numnody);
% Evaluate the exact solution.
L = Lx;
nsamp = 1001;
xsamp = linspace(-L,L,nsamp);% Uniformly sample the interval at nsamp points, including both endpoints.
[X,Y] = meshgrid(xsamp,xsamp);
uexact = exactsolution2d(X(:),Y(:));
uexact_re = reshape(uexact,nsamp,nsamp);
% Plot the exact solution.
figure
h1=mesh(xsamp,xsamp,uexact_re);
title('Real Solutions');
xlabel('x');
ylabel('y');
% saveas(h1,['./plots/real_solutions' '.jpg'])
% Plot the finite element solution.
figure
h2 = mesh(coordx,coordy,u_cal_re);
title('FEM1 Solutions');
xlabel('x');
ylabel('y');
% saveas(h2,['./plots/' num2str(k) 'FEM1' '.jpg'])
% Compute the solution and gradient errors.
u_ex = exactsolution2d(coord(:,1),coord(:,2));
u_ex_re = reshape(u_ex,numnodx,numnody);
e=0;
e2=0;
for i=1:numel
    [a,b]=error_num(i,hx,hy,coord,connect,u_cal);
    e=e+a;
    e2=e2+b;
end
error_L2 = sqrt(e) 
error_diffL2 = sqrt(e2)
error_H0 = sqrt(e+e2)
toc
