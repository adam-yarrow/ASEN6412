function mask = MEgPC_Membership(Y,lo,hi)
% Half-open boxes; include +1 on the global outer boundary.
mask = all(Y>=lo & (Y<hi | (hi==1 & Y<=hi)),1);
end
