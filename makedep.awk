#! /usr/bin/env -S awk --traditional -f
## Copyright (c) 2019 alberto Otero de la Roza <aoterodelaroza@gmail.com>
## This file is free software; distributed under GNU/GPL version 3.

##find . -type f -name '*.f90' -exec awk -f makedepf08.awk {} \;


function dirname(file){
    ## function dirname by Aleksey Cheusov
    ## https://github.com/cheusov/runawk/blob/master/modules/dirname.awk
    if (!sub(/\/[^\/]*\/?$/,"",file))
	return "."
    else if (file != "")
	return file
    else
	return "/"
}

BEGIN{
    prefix = "obj/"
}


FNR==1{
    if ((FILENAME in include) && include[FILENAME])
	file = include[FILENAME]
    else{
	file = FILENAME
	sub(/.(f|F|fpp|FPP|for|FOR|ftn|FTN|f90|F90|f95|F95|f03|F03|f08|F08)$/,"",file)
    }
}
tolower($1) == "module" && tolower($0) !~ /^[^!]+(subroutine|function|procedure)[[:blank:]]+[^!]/{
    name = tolower($2)
    #print "Name:", name
    sub(/!.*$/,"",name)
    #mod[name]=dirname(file)
    mod[name]=file
    file2=file
    sub(".*/", "", file2)
    mod2[name]=file2
}
tolower($1) == "submodule"{
    gsub(/[[:blank:]]+/,"",$0)
    gsub(/!.*$/,"",$0)
    n = split(tolower($0),arr,/[):(]/)
    #print "n:",n
    name = arr[2]"@"arr[n]
    #print "Name:", name
    smod[name]=file
    #print "smod:", smod[name]
    file2=file
    sub(".*/", "", file2)
    smod2[name]=file2
    #print "smod2:", smod2[name]
    ancestor[name] = arr[2]
    #print "ancestor:", ancestor[name]
    isancestor[ancestor[name]] = 1
    if (n >= 4){
	parent[name] = arr[2]"@"arr[3]
	isparent[parent[name]] = 1
	#print "parent:", parent[name]   
	#print "isparent:", isparent[name]   
    }
}
tolower($1) == "include"{
    incfile = tolower($0)
    sub(/^[[:blank:]]*include[[:blank:]]*.[[:blank:]]*/,"",incfile)
    sub(/[[:blank:]]*.[[:blank:]]*(!.*)?$/,"",incfile)
    idx = index(tolower($0),incfile)
    incfile = substr($0,idx,length(incfile))
    incfile = dirname(file)"/"incfile
    include[incfile] = file
    file2=file
    sub(".*/", "", file2)
    include2[incfile] = file2
    ARGV[ARGC++] = incfile
}
tolower($1) == "use"{
    name = tolower($0)
    #print "Name:", name
    sub(/^[[:blank:]]*use[[:blank:]]*/,"",name)
    #print "Name:", name
    sub(/^(.*::)?[[:blank:]]*/,"",name)
    #print "Name:", name
    sub(/[[:blank:]]*((,|!).*)?$/,"",name)
    #print "Name:", name
    usedmod[name]++
    fileuse[usedmod[name],name] = file
    file2=file
    sub(".*/", "", file2)
    fileuse2[usedmod[name],name] = prefix file2
}
END{

    #sub(".*/", "", file)
    #print "File:",file

    #for (i in mod){
    # 	printf("%s.anc:\n",sub(".*/", "",mod[i]))
    #}

    # for (i in mod){
    # 	#fil=sub(".*/", "", mod[i])
    # 	#fil=mod[i]
    # 	#fil=sub(".*/", "", fil)
    # 	printf("%s.anc:\n",prefix mod2[i])
    # 	#printf("%s.anc:\n",sub(".*/", "",mod[i]))
    # }
    
    # for (i in mod){
    # 	#printf("%s.anc:.mod/%s.mod\n",mod[i],i)
    # 	printf("%s.anc:.mod/%s.mod\n",sub(".*/", "", mod[i]),i)
    # 	#printf(".mod/%s.mod:\n",i)
    # }

    # end test

    for (i in mod){
    	## Rule 1: the anchor of a source file depends on the mod files of its modules
    	printf("%s.anc:.mod/%s.mod\n",prefix mod2[i],i)
    	printf(".mod/%s.mod:\n",i)
    	if ((i in isancestor) && isancestor[i]){
    	    ## Rule 2: the anchor of a source file depends on the smod file of those of its modules that are ancestors of a submodule
    	    #printf("%s.anc:.mod/%s.smod\n",prefix mod2[i],i)
    	    #printf(".mod/%s.smod:\n",i)
    	    #printf("%s:\n",i)
    	}
    }
    
    # for (i in smod){
    # 	printf("%s.anc:.mod/%s.smod\n",prefix ancestor[i],i)
    # }
	
    for (i in smod){
	## Rule 3: the anchor of a source file depends on the smod file of those of its submodules that are parents of a submodule
	if ((i in isparent) && isparent[i]){
	    printf("%s.anc:.mod/%s.smod\n",smod2[i],i)
	    printf(".mod/%s.smod:\n",i)
	}

	## Rule 6: submodule anchor files depend on their ancestor's anchor files
	if ((ancestor[i] in mod) && mod[ancestor[i]] && (smod[i] != mod[ancestor[i]]))
	    printf("%s.anc:%s.anc\n",prefix smod2[i],prefix mod2[ancestor[i]]);

	## Rule 7: submodule anchor files depend on their parent's anchor files
	if ((i in parent) && parent[i] && smod[i] != smod[parent[i]])
	    printf("%s.anc:%s.anc\n",smod2[i],smod2[parent[i]]);
    }

    ## Rule 5: the anchor of a source file depends on the anchor of
    ## all the non-intrinsic modules it uses
    split("", filuniq, ":")
    for (i in usedmod){
    	if ((i in mod) && mod[i]){
    	    for (j=1;j<=usedmod[i];j++){
    		if (!filuniq[fileuse[j,i],mod[i]] && fileuse[j,i] != mod[i]){
    		    filuniq[fileuse[j,i],mod[i]] = 1
    		    printf("%s.anc:%s.anc\n",fileuse2[j,i],prefix mod2[i])
    		}
    	    }
    	}
    }

    ## Rule 4: the anchor of a source file depends on all its included files and their contents
    for (i in include)
    	printf("%s.anc:%s\n",include2[i],i)
}
