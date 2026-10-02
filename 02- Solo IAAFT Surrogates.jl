using Distances, ElasticArrays, LinearAlgebra, HTTP, SparseArrays, ProgressMeter, RecurrenceAnalysis, StateSpaceSets;
using DataFrames, DelimitedFiles, CSV, DynamicalSystems, DynamicalSystemsBase, DelayEmbeddings, Statistics, Plots, StatsBase, DataFramesMeta, Random, TimeseriesSurrogates;

# set output directory:
isdir() || mkdir() 

input_data_directory = 

isdir() || mkdir() 

output_data_directory = 
output_plot_directory = 

#batchfile is a text file used to select each of the data files by name and, if needed, remember what data files go together in the analysis:
batchfilename = string(".csv")
batchfile = DataFrame(CSV.File(batchfilename))

row = 1;
n_row = length((batchfile.filename))
rthres = real(0.06); #60mm cup diameter at base of cup
lmin_range=2:40
n_surrogates = 30
set_seed = Random.seed!()
trial_lmins_A = Float64[]
surr_df = Any[]

plot_canvas_A = plot(xlabel="lmin", ylabel="DET", title="Surrogate Intra %mDET", grid=:true)

output_csv = string(output_data_directory, "S2_Intra_lmin_data.csv")

open(output_csv, "w") do io
        writedlm(io, ["Source_File" "Surrogate_Num" "Trial lmin"], ',')
end

@showprogress 1 "Computing..." for row in 1:n_row
    
    # Load in dataset for person A:
    filename = string(batchfile[row,1], ".csv")  #import filtered data
    dataname = string(input_data_directory, "/", filename)  #import filtered data
    marker_positions = DataFrame(CSV.File(dataname))
   
    # filtering to keep only points < .64 with rec_label:
    filtered_A = marker_positions[marker_positions.rec_label,:]        
    x_ts = filtered_A.filt_pos_x 
    z_ts = filtered_A.filt_pos_z 
  
    surr_x = fill(0.0, length(x_ts), n_surrogates);
    surr_z = fill(0.0, length(z_ts), n_surrogates);
    
    det_matrix_A = zeros(length(lmin_range), n_surrogates)

    surrogate_lmins_A = Float64[]

    surrogate_x = DataFrame()
    surrogate_z = DataFrame()


    row = 1;
    n_row = length((batchfile.filename))
    rthres = real(0.06); #60mm cup diameter at base of cup
    lmin_range=2:40
    n_surrogates = 30
    set_seed = Random.seed!() # use same seed as above
 
    # generate 30 timeseries surrogates per trial
    for s in 1:n_surrogates
        
        sg_x = surrogenerator(x_ts, IAAFT())
        sg_z = surrogenerator(z_ts, IAAFT())  
        
        surr_x = sg_x()
        surr_z = sg_z()
        
        surr_person = StateSpaceSet(surr_x, surr_z)

        # Determine Recurrence plot:
        RP_person = RecurrenceMatrix(surr, rthres; metric = Euclidean());

        # Test Lmin values
        for (i, l) in enumerate(lmin_range)
            res_person = rqa(RP_person.data; lmin=l)
            det_matrix_person[i, s] = res_person[:DET] 
        end
        
        # Determine L min value in which DET < 5%
        idx_person = findfirst(det_x -> det_x < 0.05, det_matrix_person[:, s])
        lmin_star_person = isnothing(idx_person) ? maximum(lmin_range) : lmin_range[idx_person]
        push!(surrogate_lmins_person, lmin_star_person)

        push!(surr_df, [datafilenames[row,1], s, lmin_star_person])

        col_name = "Surr_" * lpad(s, 2, "0")
        surrogate_x[!, col_name] = surr_x
        surrogate_z[!, col_name] = surr_z

    end
    
    trial_lmin_person = mean(surrogate_lmins_person)
    push!(trial_lmins_person, trial_lmin_person)
    global_lmin_person = median(trial_lmins_person)




    # Create DataFrame with surrogates for this trial
    open(output_csv, "a") do io
    writedlm(io, reduce(vcat, permutedims.(surr_df)), ',')
    end

    # Save the surrogates
    A_x_outputFilename = string(output_data_directory, batchfile[row,1], "_surr_x.csv")
    A_z_outputFilename = string(output_data_directory, batchfile[row,1], "_surr_z.csv")
    CSV.write(A_x_outputFilename, DataFrame(surrogate_x))
    CSV.write(A_z_outputFilename, DataFrame(surrogate_z))

    # Figure of trial L min
    
    plotname = string(batchfile[row,1])
    mean_det_profile_A = mean(det_matrix_A, dims=2)[:]
    plot_A = plot(plot_canvas_A, title="Mean Surrogate Intra %DET", lmin_range, mean_det_profile_A, label="Trial $plotname Profile", alpha=0.6, linewidth=2)
    hline!([0.05], line=:dash, color=:red, label="5% Threshold")
    vline!([trial_lmin_A], line=:dash, color=:green, label="Trial lmin ($trial_lmin_A)")  
    
    png(plot_A, string(output_plot_directory, "/", batchfile[row,1], "_surrA_plots.png"))

end

# Select the global Lmin value for S2:
global_lmin_A = median(trial_lmins_A)

histogram_plot_A = histogram(
    trial_lmins_A, 
    bins=:auto,                   
    label="S2 - Intra lmin Distribution",
    xlabel="Trial lmin Values",
    ylabel="Count (Frequency)",
    title="S2 - Overall lmin Distribution",
    fillcolor=:lightblue,
    fillalpha=0.6,
    linecolor=:white,
    grid=:true,
    legend=:topright
)

vline!(
    histogram_plot_A,
    [global_lmin_A], 
    color=:green, 
    linewidth=3, 
    style=:dash, 
    label="Global lmin ($global_lmin_A)"
)

# Display the final histogram canvas
display(histogram_plot_A)
png(histogram_plot_A, string(output_plot_directory, "/S2_Intra_lmin_plot.png"))