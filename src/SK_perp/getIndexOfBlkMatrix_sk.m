function index = getIndexOfBlkMatrix_sk(S,Ns,MatrixNo)
% @Description: To obtain the index of a subblock matrix within a matrix 
% for perpendicular propagation in SK plasmas.
% @Filename: getIndexOfBlkMatrix_sk.m
% @Author: Bai Wei (baiweiphys@gmail.com)
% @Date: 2021-09-24
% @LastEditors: Bai Wei
% @LastEditTime: 2026-01-22

SN = 2*sum(Ns)+S;
SNp1 = SN + 1;

switch MatrixNo
    case 1
        index = 1:SNp1;
    case 2
        index = SNp1+1:2*SNp1;
    case 3
        index = 2*SNp1+1:3*SNp1;
    otherwise 
        disp('MatrixNo must be a integrer for in range 1 to 3.');
end

