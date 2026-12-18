function uv = rc2uv(rc)
%RC2UV converts row and col coordinates to u and v coordinates, 
%given U = 1 at decimal column = 0.5 and V = 1 at decimal row = 0.5.

uv = [rc(2, :) + 0.5; rc(1,:) + 0.5];

end

