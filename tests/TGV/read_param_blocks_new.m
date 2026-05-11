%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% read param_blocks.ini
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fw = fopen([rep 'param_blocks.ini'],'r');

% skip header
for k=1:68
    tline=fgets(fw);
end

nbloc=fscanf(fw,'%d\n',1);

for n=1:nbloc
    for k=1:4% skip 4 lines
        tline=fgets(fw);
    end
    bl(n).ni=fscanf(fw,'%d',1);
    bl(n).ndi=fscanf(fw,'%d',1);
    fscanf(fw,'%c\n',13);
    bl(n).nj=fscanf(fw,'%d',1);
    bl(n).ndj=fscanf(fw,'%d',1);
    fscanf(fw,'%c\n',13);
    bl(n).nk=fscanf(fw,'%d',1);
    bl(n).ndk=fscanf(fw,'%d',1);
    fscanf(fw,'%c\n',13);
    for k=1:3% skip 3 lines
        tline=fgets(fw);
    end
    bl(n).CL(1)=fscanf(fw,'%d',1);
    bl(n).CL(2)=fscanf(fw,'%d',1);
    bl(n).CL(3)=fscanf(fw,'%d',1);
    bl(n).CL(4)=fscanf(fw,'%d',1);
    bl(n).CL(5)=fscanf(fw,'%d',1);
    bl(n).CL(6)=fscanf(fw,'%d\n',1);
    
    for k=1:11+bl(n).nsn
        tline=fgets(fw);
    end
end
