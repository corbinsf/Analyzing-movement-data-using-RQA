#= script to filter the data using a 2nd order low-pass filter =#
#= outputs files to filtered data, and creates plots for inspection =#
using DataFrames, DataFramesMeta, Pkg, CSV,
    ProgressMeter,
    Plots
    # Pkg.add("StatsPlots")
    # Pkg.add("Peaks")
    # Pkg.add(url="https://github.com/tungli/Findpeaks.jl")
    # Pkg.add("DSP")
    # Pkg.add("Images")
    # Pkg.add("PyPlot")

using StatsPlots, DSP, Peaks, Images, Measures, Plots.PlotMeasures , Findpeaks

#batchfile is a text file used to select each of the data files by name and, if needed, remember what data files go together in the analysis:
batchfilename = string(".csv")
batchfile = DataFrame(CSV.File(batchfilename))

row = 1;
n_row = length(batchfile.filename)

## filter data using 2nd order low-pass filter
# set parameters
sampling_rate_vive = 90
filter_order=2
filter_cutoff_freq=5

responsetype = Lowpass(filter_cutoff_freq/(sampling_rate_vive/2))
designmethod = Butterworth(filter_order)
butter = digitalfilter(responsetype,designmethod)

# set output directory:
isdir() || mkdir() 
isdir() || mkdir() 
input_data_directory = 
output_data_directory = 
output_plot_directory = 

@showprogress 1 "Computing..." for row in 1:n_row
       
    filenameA = string(batchfile[row,1], ".csv") #import raw files for preprocessing
    
    data_A = string(input_data_directory, "/", filenameA) #import raw files for preprocessing
    
    marker_positions_A = DataFrame(CSV.File(data_A))

    raw_positions_A = DataFrames.select(marker_positions_A, :pos_x, :pos_z)
    # A_x_raw_plot = @df raw_positions_A Plots.plot(:pos_x)  #taking a look at the raw plots
    # A_z_raw_plot = @df raw_positions_A Plots.plot(:pos_z)  #taking a look at the raw plots
    # A_raw_plots = Plots.plot(A_x_raw_plot, A_z_raw_plot, layout = (2,1))

    ncolumn = size(data_A, 2) |> Int;

    # Person A: Creating the filtered data:
    filt_raw_positions_A = DataFrame()
    filt_raw_positions_A.filt_pos_x_1 = resample(filtfilt(butter, raw_positions_A.pos_x), 1/3) 
    filt_raw_positions_A.filt_pos_z_1 = resample(filtfilt(butter, raw_positions_A.pos_z), 1/3)

    A_x_filt_plot = @df filt_raw_positions_A Plots.plot(:filt_pos_x_1) #taking a look at the filtered plots
    A_z_filt_plot = @df filt_raw_positions_A Plots.plot(:filt_pos_z_1)  #taking a look at the filtered plots
    A_filt_plots = Plots.plot(A_x_filt_plot, A_z_filt_plot, layout = (2,1))

    A_all_plots = Plots.plot(A_raw_plots, A_filt_plots, layout = (1,2))
    # plot!(size=(700, 700)) 

    data_x = marker_positions.filt_pos_x 
    data_z = marker_positions.filt_pos_z 
    data_names = names(marker_positions) |> permutedims; # use this for ami plotting
    person_data = Matrix(marker_positions)

    #person A: truncating the data
    valleys_A = findminima(filt_raw_positions_A.filt_pos_x_1) |> peakproms!(min=.2) |> peakwidths(min=10) |> peakheights!(min=-2;max=.1)
    plotpeaks(filt_raw_positions_A.filt_pos_x_1, valleys_A.indices)
    plot!(size=(1500, 800))    

    peaks_A = findmaxima(filt_raw_positions_A.filt_pos_x_1) |> peakproms!(min=.1) |> peakwidths!(min=10) |> peakheights!(min = .55, max=.9)
    plotpeaks(filt_raw_positions_A.filt_pos_x_1, peaks_A.indices; show_prominences=true, show_widths=true)
    plot!(size=(1500, 800)) 

    cup_start_A = valleys_A.indices[1]
    indx = if length(peaks_A.indices) .> 5 indx = 5
    else indx = length(peaks_A.indices)
    end
        
    cup_end_A = peaks_A.indices[indx] 
    
    filter_positions_A = filt_raw_positions_A[cup_start_A:cup_end_A, :] 
    filter_positions_A = select(filter_positions_A, :filt_pos_x_1, :filt_pos_z_1, :filt_pos_x_1 => (filt_pos_x_1 -> filt_pos_x_1 .- filt_pos_x_1[1]) => :filt_pos_x_scaled) 
    filter_positions_A = select(filter_positions_A, :filt_pos_x_1, :filt_pos_z_1, :filt_pos_x_scaled, :filt_pos_z_1 => (filt_pos_z_1 -> filt_pos_z_1 .- filt_pos_z_1[1]) => :filt_pos_z_scaled) 
    filter_positions_A = select(filter_positions_A, :filt_pos_x_1, :filt_pos_z_1, :filt_pos_x_scaled, :filt_pos_z_scaled, :filt_pos_x_scaled  => (filt_pos_x_scaled -> filt_pos_x_scaled .< 0.64) => :rec_label)     
    
    #plotting the regular degular data:
    plot_raw_positions_A = DataFrame()
    timestampA = 1:nrow(filt_raw_positions_A) 
    plot_raw_positions_A.pos_x_1 = filt_raw_positions_A[!, 1] #.* -1
    plot_raw_positions_A.pos_z_1 = filt_raw_positions_A[!, 2] #.* -1

    plot_raw_positions_A_x = DataFrames.select(plot_raw_positions_A, :pos_x_1)
    plot_raw_positions_A_x = hcat(timestampA, plot_raw_positions_A_x)
    plot_raw_positions_A_x = DataFrames.stack(plot_raw_positions_A_x)

    plot_raw_positions_A_z = DataFrames.select(plot_raw_positions_A, :pos_z_1)
    plot_raw_positions_A_z = hcat(timestampA, plot_raw_positions_A_z)
    plot_raw_positions_A_z = DataFrames.stack(plot_raw_positions_A_z)

    A_x_raw_plot = @df plot_raw_positions_A_x Plots.plot(:x1, :value, group = :variable,
    linecolor = :blue,
    title = "\nPerson A: Raw pos_x(t) - vertical lines define boundaries of pick & place task",
    
    titlefontsize = 9,
    xlabel = "Timestamp",
    ylabel = "x (raw, m)",
    guidefontsize = 10,
    linewidth = 2,
    # xlims = (0, .9),
    ylims = (-.30, 1.20),
    legendfontsize = 8,    
    )
    # A_z_raw_plot = @df plot_raw_positions_A_z Plots.plot(:x1, :value, group = :variable)
    # A_raw_plots = Plots.plot(A_x_raw_plot, A_z_raw_plot, layout = (2,1))
    vline!([cup_start_A,cup_end_A], color = :green, linestyle = :dash, label = "Task Zone") 
    # plot!(size=(1000, 600)) 
    # hline!([0.64])


    A_z_raw_plot = @df plot_raw_positions_A_z Plots.plot(:x1, :value, group = :variable,
    linecolor = :blue,
    title = "\nPerson A: Raw pos_z(t) - vertical lines define boundaries of pick & place task",
    
    titlefontsize = 9,
    xlabel = "Timestamp",
    ylabel = "z (raw, m)",
    guidefontsize = 10,
    linewidth = 2,
    # xlims = (0, .9),
    ylims = (-.3, .9),
    legendfontsize = 8,    
    )
    vline!([cup_start_A,cup_end_A], color = :green, linestyle = :dash, label = "Task Zone") 


    #plotting the TRUNCATED data:
    plot_filt_positions_A = DataFrame()
    timestampA = 1:nrow(filter_positions_A) 
    plot_filt_positions_A.pos_x_1 = filter_positions_A[!, 3]
    plot_filt_positions_A.pos_z_1 = filter_positions_A[!, 4]
    # plot_filt_positions_A.rec_label = filter_positions_A[!, 5]

    plot_filt_positions_A_x = DataFrames.select(plot_filt_positions_A, :pos_x_1)
    plot_filt_positions_A_x = hcat(timestampA, plot_filt_positions_A_x)
    plot_filt_positions_A_x = DataFrames.stack(plot_filt_positions_A_x)

    plot_filt_positions_A_z = DataFrames.select(plot_filt_positions_A, :pos_z_1)
    plot_filt_positions_A_z = hcat(timestampA, plot_filt_positions_A_z)
    plot_filt_positions_A_z = DataFrames.stack(plot_filt_positions_A_z)

    A_x_cut_plot = @df plot_filt_positions_A_x Plots.plot(:x1, :value, group = :variable, linecolor = :blue,
    title = "\nPerson A: pos_x(t) - centered",
    titlefontsize = 9,xlabel = "Timestamp",
    ylabel = "x (centered, m)",
    guidefontsize = 10,
    linewidth = 2,
    # xlims = (0, .9),
    ylims = (0, 1.2),
    legendfontsize = 8, 
       
    )
    hline!([0.64], linecolor = :green, label = "Done Zone")
    
    A_z_cut_plot = @df plot_filt_positions_A_z Plots.plot(:x1, :value, group = :variable, linecolor = :blue,
    title = "\nPerson A: pos_z(t) - centered",
    titlefontsize = 9,xlabel = "Timestamp",
    ylabel = "z (centered, m)",
    guidefontsize = 10,
    linewidth = 2,
    # xlims = (0, .9),
    ylims = (-.3, .9),
    legendfontsize = 8, 
       
    )
    
    A_x_plots = Plots.plot(A_x_raw_plot, A_x_cut_plot, layout = 2, size=(1100,600), margin=7mm) 
    A_z_plots = Plots.plot(A_z_raw_plot, A_z_cut_plot, layout = 2, size=(1100,600), margin=7mm) 

    A_plots = Plots.plot(A_x_plots, A_z_plots, layout = (2,1), size=(1400,1200))

    filter_positions_A.filt_pos_x_scaled2 = ifelse.(filter_positions_A.rec_label .== false, filter_positions_A.filt_pos_x_scaled .* 100, filter_positions_A.filt_pos_x_scaled)

    final_filt_data_A = DataFrames.select(filter_positions_A, :filt_pos_x_scaled2, :filt_pos_z_scaled, :rec_label)
    rename!(final_filt_data_A, :filt_pos_x_scaled2 => :filt_pos_x)
    rename!(final_filt_data_A, :filt_pos_z_scaled => :filt_pos_z)

    ## output dataframe for saving
    out_df_A = final_filt_data_A[1:end,:] 

    png(A_plots, string(output_plot_directory, "/", batchfile[row,1], "_ts_plots.png"))
    CSV.write(string(output_data_directory, "/", batchfile[row,1], "_ts.csv"), out_df_A)

end
