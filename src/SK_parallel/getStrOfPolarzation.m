function getStr = getStrOfPolarzation(idx_dEB)

switch idx_dEB
    case 1
        getStr = '$dE_x$';
    case 2
        getStr = '$dE_y$';
    case 3
        getStr = '$dE_z$';
    case 4
        getStr = '$dB_x$';
    case 5
        getStr = '$dB_y$';
    case 6
        getStr = '$dB_z$';
    case 7
        getStr = '$dU_E$';
    case 8
        getStr = '$dU_B$';
    case 9
        getStr = '$\frac{dU_E}{dU_E+dU_B}$';
    case 10
        getStr = '$E_x^2/E^2$';
    case 11
        getStr = '$E_y^2/E^2$';
    case 12
        getStr = '$E_z^2/E^2$';
    case 13
        getStr = '$\frac{|k\cdot E|^2}{k^2*|E|^2}$';
    case 14
        getStr = '$\frac{|k\cdot E|^2}{k\cdot E + |k\times E|^2}$';
    case 15
        getStr = '$B_x^2/B^2$';
    case 16
        getStr = '$B_y^2/B^2$';
    case 17
        getStr = '$B_z^2/B^2$';
    case 18
        getStr = 'ellipticity';
    case 19
        getStr = 'angle of $B$ major axis';
    case 20
        getStr = '$|B_y/B_x|$';
    case 21
        getStr = '$\angle(B_y/B_x)$';
    case 22
        getStr = '$dJ_x$';
    case 23
        getStr = '$dJ_y$';
    case 24
        getStr = '$dJ_z$';
    otherwise
        warning('Unexpected plot type. No plot created.');
end

