function getStr = getStrOfPolarzation(idx_dEB)

switch idx_dEB
    case 1
        getStr = 'dEx';
    case 2
        getStr = 'dEy';
    case 3
        getStr = 'dEz';
    case 4
        getStr = 'dBx';
    case 5
        getStr = 'dBy';
    case 6
        getStr = 'dBz';
    case 7
        getStr = 'dUE';
    case 8
        getStr = 'dUB';
    case 9
        getStr = 'dUE/(dUE+dUB)';
    case 10
        getStr = 'Ex^2/E^2';
    case 11
        getStr = 'Ey^2/E^2';
    case 12
        getStr = 'Ez^2/E^2';
    case 13
        getStr = '|k dot E|^2/(k^2*|E|^2)';
    case 14
        getStr = '|k dot E|^2/(kdotE + |k cross E|^2)';
    case 15
        getStr = 'Bx^2/B^2';
    case 16
        getStr = 'By^2/B^2';
    case 17
        getStr = 'Bz^2/B^2';
    case 18
        getStr = 'ellipticity';
    case 19
        getStr = 'angle of B major axis';
    case 20
        getStr = '|By/Bx|';
    case 21
        getStr = 'angle(By/Bx)';
    case 22
        getStr = 'dJx';
    case 23
        getStr = 'dJy';
    case 24
        getStr = 'dJz';
    otherwise
        warning('Unexpected plot type. No plot created.');
end

