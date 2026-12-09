#!/usr/bin/env Rscript

###############################################################################

library(MASS);
library('getopt');

options(useFancyQuotes=F);
options(digits=5)

params=c(
	"inputfile", "i", 1, "character",
	"outputfile", "o", 1, "character"
);

opt=getopt(spec=matrix(params, ncol=4, byrow=TRUE), debug=FALSE);
script_name=unlist(strsplit(commandArgs(FALSE)[4],"=")[1])[2];

script_path=paste(head(strsplit(script_name, "/")[[1]], -1), collapse="/");
source(paste(script_path, "/../../Metadata/OutputFileLibrary/OutputFileLibrary.r", sep=""));


usage = paste(
	"\nUsage:\n", script_name, "\n",
	"	-i <Input Biomass Equation File>\n",
	"	-o <Output Results>\n",
	"\n");

if(
	!length(opt$inputfile) ||
	!length(opt$outputfile)
){
	cat(usage);
	q(status=-1);
}

InputFile=opt$inputfile;
OutputFile=opt$outputfile;

options(width=180);

###############################################################################

load_biomass_data=function(fname){
	raw_mat=as.data.frame(read.delim(fname,  header=TRUE, check.names=FALSE, sep="\t"));
	headers=colnames(raw_mat);

	cat("Headers:\n");
	print(headers);

	outmat=matrix(character(), nrow=nrow(raw_mat), ncol=3);
	colnames(outmat)=c("TaxaID", "In", "Out");
	outmat[,"TaxaID"]=raw_mat[,"species"];

	biomass_eq=raw_mat[,"biomass_equation"];

	inout=strsplit(biomass_eq, " --> ");

	for(i in 1:length(inout)){
		outmat[i,"In"]=inout[[i]][1];
		outmat[i,"Out"]=inout[[i]][2];
	}
	
	return(outmat);
}

cat("Loading Biomass File...\n");
biomass_mat=load_biomass_data(InputFile);
#print(biomass_mat);

#------------------------------------------------------------------------------

biomass_formula_to_array=function(str){
	#cat(str, "\n");
	components=strsplit(str, "\\+")[[1]];
	#print(components);
	components=trimws(components);
	#print(components);

	out_coef=c();
	out_name=c();

	num_comp=length(components);

	for(i in 1:num_comp){
		spres=strsplit(components[i], " ")[[1]];
		if(length(spres)==1){
			out_coef=c(out_coef, 1);	
			out_name=c(out_name, spres[1]);	
		}else{
			out_coef=c(out_coef, as.numeric(spres[1]));	
			out_name=c(out_name, spres[2]);	
		}
	}

	names(out_coef)=out_name;
	return(out_coef);
}


biomass_formulas_to_components=function(bm_mat){

	num_taxa_ids=nrow(bm_mat);

	in_list=list();
	out_list=list();

	for(i in 1:num_taxa_ids){
		in_arr=biomass_formula_to_array(bm_mat[i,"In"]);
		out_arr=biomass_formula_to_array(bm_mat[i,"Out"]);
		in_list[[bm_mat[i,"TaxaID"]]]=in_arr;
		out_list[[bm_mat[i,"TaxaID"]]]=out_arr;
	}

	res_list=list();
	res_list[["In"]]=in_list;
	res_list[["Out"]]=out_list;
	return(res_list);
}

cat("Splitting formulas into components list...\n");
biomass_comps_list=biomass_formulas_to_components(biomass_mat);
#print(biomass_comps_list);

#------------------------------------------------------------------------------

biomass_comps_to_padded_mat=function(bm_comps_lst){

	list_to_mat=function(comp_list){
		num_taxaids=length(comp_list);

		uniq_components=c();
		for(i in 1:num_taxaids){
			uniq_components=unique(c(uniq_components, names(comp_list[[i]])));
		}
		uniq_components=sort(uniq_components);
		num_uniq_comp=length(uniq_components);

		outmat=matrix(0, nrow=num_taxaids, ncol=num_uniq_comp);	
		colnames(outmat)=uniq_components;
		rownames(outmat)=names(comp_list);

		for(i in 1:num_taxaids){
			comp=names(comp_list[[i]]);
			outmat[i, comp]=comp_list[[i]][comp];
		}

		#print(outmat);
		return(outmat);
	}

	res=list();
	res[["In"]]=list_to_mat(bm_comps_lst[["In"]]);
	res[["Out"]]=list_to_mat(bm_comps_lst[["Out"]]);
	return(res);

}

cat("Combining components to padded matrix...\n");
comp_mat_list=biomass_comps_to_padded_mat(biomass_comps_list);

distmat_in=dist(comp_mat_list[["In"]])^0.25;
distmat_out=dist(comp_mat_list[["Out"]])^0.25;

##############################################################################

pdf(paste(OutputFile, ".pdf", sep=""), height=11, width=8.5);


cat("Generating dendrograms...\n");
par(mar=c(2,1,4,20));

hc_in=as.dendrogram(hclust(distmat_in));
plot(hc_in, horiz=T, main="Input Biomass");

hc_out=as.dendrogram(hclust(distmat_out));
plot(hc_out, horiz=T, main="Output Biomass");

#------------------------------------------------------------------------------

plot_hists=function(comp_mat_lst){

	inout_nm=names(comp_mat_lst);

	for(i in inout_nm){
		par(mfrow=c(1,1));
		par(mar=c(0,0,0,0));
		plot_title_page(paste(i, " Biomass Components", sep=""));

		par(mfrow=c(6,4));

		comp_mat=comp_mat_lst[[i]];

		comp_names=colnames(comp_mat);
		num_comp=ncol(comp_mat);

		plot_text(c(
			paste(i, " Biomass Components", sep=""),
			"",
			comp_names));

		# Histogram
		par(mar=c(3,3,3,1));
		for(i in 1:num_comp){
			#print(comp_mat[,i])
			hist(comp_mat[,i], main=comp_names[i], breaks=20);
		}

		# Correlations
		cormat=cor(comp_mat);
		cormat[is.na(cormat)]=0;
		distmat=as.dist(1-abs(cormat));
		hc=hclust(distmat, method="ward.D2");
		ord=hc$order
		cormat=cormat[ord, ord];

		print(cormat);

		paint_matrix(cormat, title="Correlations", 
			plot_min=-1, plot_max=1,
			plot_row_dendr=F, 
			plot_col_dendr=F, 
			suppress_grid_lines=T, suppress_value_labels=T);

		paint_matrix(comp_mat^.25, plot_col_dendr=T, plot_row_dendr=T, 
			suppress_grid_lines=T,
			suppress_value_labels=T);
	}
	
}
cat("Generate histograms...\n");
plot_hists(comp_mat_list);

##############################################################################

write_matrices_to_file=function(comp_mat_lst, fileroot){

	inout_nm=names(comp_mat_lst);
	for(i in inout_nm){
		outmat=comp_mat_lst[[i]];
		cnames=colnames(outmat);
		outmat=cbind(rownames(outmat), outmat);
		colnames(outmat)=c("TaxonID", cnames);
		write.table(outmat, paste(fileroot, ".", i, ".tsv", sep=""), 
			quote=F, sep="\t", row.names=F, col.names=T);
	}



}
write_matrices_to_file(comp_mat_list, OutputFile);

##############################################################################

cat("Done.\n");
dev.off();

print(warnings());
q(status=0);
