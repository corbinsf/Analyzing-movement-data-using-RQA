# using Pkg
# Pkg.add("DataFrames"); 
# Pkg.add("DataFramesMeta")
# Pkg.add("CSV");
# Pkg.add("DelayEmbeddings");
# Pkg.add("DynamicalSystems"); # RQA package
# Pkg.add("Statistics");
# Pkg.add("StatsBase");
# Pkg.add("Plots"); # plotting
# Pkg.add("LinearAlgebra"); # diag caculation
# Pkg.add("Distances"); # matrix pairwise distances
# Pkg.add("ElasticArrays"); # efficient matrices
# Pkg.add("HTTP"); # get files from the internet
# Pkg.add("RecurrenceAnalysis"); # updating recurrence packages

using Distances, ElasticArrays, LinearAlgebra, HTTP, SparseArrays, ProgressMeter, RecurrenceAnalysis, StateSpaceSets;
using DataFrames, CSV, DynamicalSystems, DynamicalSystemsBase, DelayEmbeddings, Statistics, Plots, StatsBase, DataFramesMeta;

#batchfile is a text file used to select each of the data files by name and, if needed, remember what data files go together in the analysis:
batchfilename = string(".csv")
batchfile = DataFrame(CSV.File(batchfilename))

row = 1;
n_row = length((batchfile.filename))
rthres = real(0.06) # Bottom cup diameter in meters
lmin = Int(round()) # Global L min for S2, from surrogate analysis; round val

# set output directory:
isdir() || mkdir() 
isdir() || mkdir() 
input_data_directory = 
output_data_directory = 
output_plot_directory = 


@showprogress 1 "Computing..." for row in 1:n_row
    # Step 1 ----- load in dataset for person A:

    filename = string(batchfile[row,1], ".csv") #import filtered data
    dataname = string(input_data_directory, "/", filename) #import filtered data
    marker_positions = DataFrame(CSV.File(dataname))

    data_x = marker_positions.filt_pos_x 
    data_z = marker_positions.filt_pos_z 
    data_A = StateSpaceSet(data_x, data_z)

    data_names = names(marker_positions) |> permutedims; # use this for ami plotting
    
    ncolumn = size(data_A, 2) |> Int;
    person_data = Matrix(marker_positions)

    nbins = 10;
    # maxlag = 300;
    dim = 1; #number of data dimensions in each axis of movement; in this case 1 for each solo trial

    ## Person 1
    lags_p1 = zeros(ncolumn);
    maxlag = (size(data_A, 1) * .05) |> round |> Int;

    plotMI_p1 = zeros(maxlag+1, ncolumn);
    
    for dimension in 1:ncolumn
        plotMI_p1[:,dimension] = selfmutualinfo(data_A[:,dimension],0:1:maxlag; nbins=nbins);
        lags_p1[dimension] = estimate_delay(data_A[:,dimension], "mi_min", 0:1:maxlag; nbins=nbins);
    end
    
    τ = maximum(lags_p1) |> Int;

    delay = τ 

    # Step 2 ------ construct Recurrence Matrix
    RP = RecurrenceMatrix(data_A, rthres; metric = Euclidean());
     
    # Step 3 ------ Recurrence quantification
    rqaOutput = rqa(NamedTuple, RP; lmin = lmin);
    # df_out = DataFrame()

    # Step 4 ------- Construct output data frame
    
    # df_rqa = DataFrame([rqaOutput])
    # append!(df_rqa, DataFrame(delay = [delay]))
    # parameters = (delay = delay, rqaOutput);
   
    df_out = DataFrame([merge((delay = τ,), rqaOutput)])   # one row, delay first

    # Step 5 ------- Construct output data frame
    # df_mets = hcat(delay, df_rqa) 
    out_data_filename = string(output_data_directory, "/", batchfile[row,1], "_mdRQA.csv")
    CSV.write(out_data_filename, df_out);
    
    # Step 5 ------ Recurrence Plot
    # # movement timeseries plots
    person_plot_p1 = plot(data, labels = data_names);
    

    pX, pZ = coordinates(RP);
    rec_plot_p1 = scatter(pX, pZ, markersize = 0.5, markercolor = :black, legend = false);
    plot!([1, length(data_x)], [1, length(data_x)], color=:red, linewidth=1, style=:solid, label="LOI")
    
    diagnostic_plots = plot(person_plot_p1, rec_plot_p1, layout = (1,2));
    # plot!(diagnostic_plots, size=(500,500));
    
    diagnostic_plots_filename = string(output_plot_directory, "/", batchfile[row,1], "_mdRQA.png")
    png(diagnostic_plots, diagnostic_plots_filename)

end 
