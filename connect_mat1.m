% Build the triangular element-to-node connectivity.
function connect_mat = connect_mat1( numnodx,numnody,nel)
% Inputs: numbers of nodes in x and y, and degrees of freedom per element.
% Output: global node indices for each triangular element.
xn = 1:(numnodx*numnody);% Number all grid nodes consecutively.
A = reshape(xn,numnodx,numnody);% Arrange node indices on the rectangular grid.
for j=1:numnody-1
    for i=1:numnodx-1
        a = A(i:i+1,j:j+1);
        a_vec = a(:);
        connect_mat(2*i+2*(j-1)*(numnody-1)-1:2*i+2*(j-1)*(numnody-1),1:nel) = [a_vec([1 4 3])';a_vec([4 1 2])'];
    end
end
end