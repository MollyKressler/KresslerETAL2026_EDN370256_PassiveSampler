## - Analysis and results for eDNA in Cornwall 


## created 29 September 2023 
## by Molly M Kressler

########
## Load data  
########
## cleaned in pipeline documents

pacman::p_load(sf,tidyverse,dplyr,ggplot2, patchwork, cowplot,lubridate,flextable, rnaturalearth, lme4, modelsummary, readr, readxl, ftExtra, ggpubr)


## qPCR results, all species, not standards, test assay positive nor negative test controls 
fieldsamples.sf <- st_as_sf(st_read('EDNA/data_edna/qPCRresults/processedQPCRresults_cornwallspecies_june2024.shp'),crs='WGS84')%>%
		rename(Assay.Role = Assy_Rl, Target.Name = Trgt_Nm, sampleID = samplID, ratio260.280 = r260_28, ratio260.230 = r260_23, sampledate = sampldt, method.subsample = mthd_sb, sampling.date = smplng_, recorded.by = rcrdd_b, passengers = pssngrs, time.timeIN = tm_tmIN, method.type = mthd_ty, Reporter = Reportr, Quencher = Quenchr, Sample.Name = Smpl_Nm, intercept = intrcpt, r.squared = r_squrd, efficiency = effcncy, loq_check = lq_chck, reliable = reliabl, copies.techrepavg = cps_tch, copies.sampavg = cps_smp, Well.Position = Wll_Pst, NTC.Amplified = NTC_Amp)%>%
		filter(NTC.Amplified == 0)%>%
		dplyr::select(-NTC.Amplified)
	


fieldsamples <- read.csv('EDNA/data_edna/qPCRresults/processedQPCRresults_cornwallspecies_june2024.csv')%>%
	filter(NTC.Amplified == 0)%>%
	dplyr::select(-NTC.Amplified) # st_write converted the TRUE/FALSE to 0s and 1s. 0 = TRUE and 1 = FALSE. This removes any plate where the NTC amplified before the LOQ. 

sp3 <- fieldsamples.sf %>% distinct(eventID, .keep_all = TRUE) %>%
		dplyr::select(eventID,geometry)

## qPCR standards, test assay positive and negative test controls 
controls <- read.csv('EDNA/data_edna/qPCRresults/processedqPCRresults_2024_lab_controls_standards_formattedForTables_cornwallspecies.csv')

## glmer RDS

lm1 <- readRDS('EDNA/data_edna/glmer1_methodtype_copiesTechRep_intxTaxa_REeventid_Poisson.RDS')
lm2 <- readRDS('EDNA/data_edna/glmer2_soaktime_copiesTechRep_REeventid.RDS')

## land shapes
coastalwater <- st_as_sf(st_read('EDNA/data_edna/kernow_ios_coastalwater.shp'), crs='WGS84') %>% st_transform(crs = 'WGS84')
kernow <- st_as_sf(st_read('EDNA/data_edna/kernow.shp'), crs='WGS84')
ios <- st_as_sf(st_read('EDNA/data_edna/islesofscilly.shp'), crs='WGS84')
kernios <- st_as_sf(st_union(kernow, ios), crs='WGS84')
kernios <- st_transform(kernios, crs='WGS84')
## inset globe 
uk <- ne_countries(scale='medium', returnclass = 'sf') %>% dplyr::select(sovereignt,region_un, region_wb, subregion,name_sort,abbrev,admin, geometry) %>% filter(admin == 'United Kingdom')
uk
	# ggplot()+geom_sf(data = uk, fill = 'grey72', col='black')


#########
## - Maps 
#########

## - Sampling locations, replicate level 
	uk.map <- ggplot()+
		geom_sf(data = uk)+
		geom_rect(aes(xmin=-6.5,xmax=-4,ymin=49.5,ymax=51),col='deeppink4',fill='deeppink2',alpha=0.4,lwd=.8)+
		theme_void()+
		theme(axis.text.y = element_blank(),axis.ticks.y = element_blank(),axis.text.x = element_blank(),axis.ticks.x = element_blank(), panel.border = element_rect(fill=NA, colour = 'black'), panel.background = element_rect(fill = 'white', color = NA))
	uk.map

	sample_location_extractions <- ggplot()+
		geom_sf(data=coastalwater,fill='cadetblue4', col=NA, lwd=0.5, alpha = 0.5)+
		geom_sf(data=kernios, lwd=0.5)+
		geom_sf(data=sp3, col='#000A52',size=5,pch=20, alpha = 0.5)+
		theme_bw()+
		theme(axis.text.y = element_text(size = 18, angle = 90, hjust = 0.5),axis.text.x = element_text(size = 18))+
		scale_y_continuous(limits = c(49.5,51), breaks = c(50,51))+
		scale_x_continuous(limits = c(-4, -6.5), breaks = c(-4, -5, -6))
	#sample_location_extractions only one point per location

	map <- ggdraw()+
		draw_plot(sample_location_extractions)+
		draw_plot(uk.map, height=0.4, x = -0.29, y = 0.52)
	
	ggsave(map,file = 'EDNA/data_edna/figures_and_tables/samplinglocations_2023_withUKinset.png',device='png',units='in',dpi=850,height=5.5,width=5.5)
	#	ggsave(map,file = 'EDNA/data_edna/figures_and_tables/samplinglocations_2023_withUKinset_themeVoid.png',device='png',units='in',dpi=450,height=5.5,width=5.5)
 
	## Distance from shore 

	sp11 <- fieldsamples.sf %>% mutate(dist2shore.km = st_distance(fieldsamples.sf, kernios)/1000)
	min(sp11$dist2shore.km) # 0.03 km
	median(sp11$dist2shore.km) # 6.149 km
	max(sp11$dist2shore.km) # 50.585 km


## -  Detections of species at locations (Dec24/Jan25)

## - Four panel map: sampling location and species specific detections (Dec24/Jan25) 
		# map - sampling locations with uk map 
	p <- fieldsamples.sf %>% 
			dplyr::select(eventID, Sample.Name, Target.Name,copies.sampavg, method.type, geometry)%>%
			filter(!is.na(copies.sampavg))%>%
			filter(copies.sampavg != 0)%>% 
			filter(!str_ends(Sample.Name,'.4'))%>%
			group_by(Sample.Name, Target.Name)%>%
			distinct(Sample.Name, Target.Name, .keep_all = TRUE)%>%
			ungroup()
 
	sp3 <- fieldsamples.sf %>% distinct(eventID, .keep_all = TRUE) %>%
				 dplyr::select(eventID,geometry)%>%
				 mutate(Target.Name = 'Locations', copies.sampavg = 200, method.type = 'location', Sample.Name = '100.100') # need to give them a false value for copies, target name and maethod type, so that the plot can show points (this data is just for the locations map)

	mapdata <- bind_rows(sp3, p)

	labels = c('A','B','C','D')
	names(labels) = c('Locations', 'Engraulis', 'Scomber', 'Prionace')

	detts <- ggplot()+ 
			geom_sf(data=coastalwater,fill='#03002E', col=NA, lwd=0.5, alpha = 0.5)+
			geom_sf(data=kernios, lwd=0.5)+
			geom_sf(data=st_jitter(mapdata, factor = 0.015), aes(col = factor(interaction(Target.Name, method.type)), fill = factor(interaction(Target.Name, method.type)), alpha = Target.Name, shape = factor(interaction(Target.Name, method.type)), size = log(copies.sampavg)))+
			theme_bw()+
			scale_y_continuous(limits = c(49.4,50.8), breaks = c(49.5,50,50.5))+
			scale_x_continuous(limits = c(-4, -6.5), breaks = c(-4, -5, -6))+
			facet_wrap(~factor(Target.Name, levels = c('Locations', 'Engraulis', 'Scomber', 'Prionace'), labels = labels), ncol = 2)+
      theme(strip.background = element_rect(color = NA, fill = NA), strip.text = element_text(size = 12, hjust = 0))+
      scale_alpha_manual(values = c(0.7, 1, 0.7, 0.7))+
      scale_shape_manual(values = c(19, 20, 19, 19, 25, 20, 25, 25), name = 'Method')+
      scale_size(range = c(0,9))+
			scale_color_manual(values=c('#000052','#DAA507','#DAA507','#DAA507','#8EC7D2','#8EC7D2','#8EC7D2','#8EC7D2'), name = 'Method')+
			scale_fill_manual(values=c('#000052','#DAA507','#DAA507','#DAA507','#8EC7D2','#DAA507','#8EC7D2','#8EC7D2'), name = 'Method')+
			guides(alpha = 'none', size = 'none', shape = 'none', color = 'none', fill = 'none')
		detts

	ggsave(detts, file = 'EDNA/data_edna/figures_and_tables/samplinglocations_andspeciesdetections.png', device = 'png', units = 'in', dpi = 850)

#########
## - Descriptive general stats
#########

	### metaprobes, for concentration

		cM <- fieldsamples %>% 
				filter(method.type == 'metaprobe')%>%
				dplyr::select(Sample.Name,  dnaCont)%>%
				distinct()%>%
				as_tibble() #just concentration	for metaprobes
		
		cM.all.summary <- cM%>%
				summarise(median = median(dnaCont), mean = mean(dnaCont), sd = sd(dnaCont), min = min(dnaCont), max = max(dnaCont))

		cM.thatdetectedshit <- fieldsamples%>% 
				filter(method.type == 'metaprobe')%>%
				dplyr::select(Sample.Name, Target.Name, copies.sampavg, dnaCont)%>%
				filter(copies.sampavg != 0)%>%
				distinct(Sample.Name, Target.Name, .keep_all=TRUE)%>%
				as_tibble() # concentration of only those which detected something
		
		cM.detected.summary <- cM.thatdetectedshit%>%
				summarise(median = median(dnaCont), mean = mean(dnaCont), sd = sd(dnaCont), min = min(dnaCont), max = max(dnaCont))

		summary(cM)

	### waterbottles, for concentration

		cWB <- fieldsamples %>% 
				filter(method.type == 'waterbottle')%>%
				dplyr::select(Sample.Name,  dnaCont)%>%
				distinct()%>%
				as_tibble()%>% 
				filter(!str_ends(Sample.Name,'.4'))#just concentration	for water bottles
		
		cWB.all.summary <- cWB%>%
				summarise(median = median(dnaCont), mean = mean(dnaCont), sd = sd(dnaCont), min = min(dnaCont), max = max(dnaCont))

		cWB.thatdetectedshit <- fieldsamples%>% 
				filter(method.type == 'waterbottle')%>%
				dplyr::select(Sample.Name, Target.Name, copies.sampavg, dnaCont)%>%
				filter(copies.sampavg != 0)%>%
				distinct(Sample.Name, Target.Name, .keep_all=TRUE)%>%
				as_tibble()%>% 
				filter(!str_ends(Sample.Name,'.4')) # concentration of only those which detected something
		
		cWB.detected.summary <- cWB.thatdetectedshit%>%
				summarise(median = median(dnaCont), mean = mean(dnaCont), sd = sd(dnaCont), min = min(dnaCont), max = max(dnaCont))

	### concentration of dsDNA threshold recommendation for metaprobes 
			nrow(cM) # 42 total sampling replicates, metaprobes 
			nrow(cM.thatdetectedshit) # 4 
		# how many samples sat below 1 ng/µL?
			cM %>% 
				filter(dnaCont < 1)%>%
				tally() ## 12 sam[pling replicates were below the 1ng/µL threshold option

		# how many samples sat below 0.5 ng/µL?
			cM %>% 
				filter(dnaCont < 0.5)%>%
				tally() ## 12 sampling replicates were below the 1ng/µL threshold option

		## This would suggest you could set a concentration threshold of 1ng/µL to amplify metaprobe sampling replicates. You would have only lost 29% of the total replicates, which still makes the metaprobes more cost effective if operatign under the 2:1 suggestion.
				12/42*100 # 28.5%

	## how many of each method detected something?
			fM.techrepspooled.thatdetected <- fieldsamples %>% 
				dplyr::select('Target.Name','Sample.Name', 'eventID', 'method.type', starts_with('copies.'), 'testID',sampling.date)%>%
				as_tibble()%>% 
				filter(method.type == 'metaprobe')%>%
					group_by(Target.Name, Sample.Name)%>%
					distinct(Target.Name,Sample.Name, .keep_all=TRUE)%>%
					ungroup()%>%
				filter(copies.sampavg != 0)

				options(pillar.sigfig = 5)
				sumFish.fM <- fM.techrepspooled.thatdetected%>%
						filter(Target.Name == c('Engraulis','Scomber'))%>%
						summarise(mean.fish = mean(copies.sampavg))
				sumShark.fM <- fM.techrepspooled.thatdetected%>%
						filter(Target.Name == 'Prionace')%>%
						summarise(mean.fish = mean(copies.sampavg))

			fWB.techrepspooled.thatdetected <- fieldsamples %>% 
				dplyr::select('Target.Name','Sample.Name', 'eventID', 'method.type', starts_with('copies.'), 'testID',sampling.date)%>%
				as_tibble()%>% 
				filter(!str_ends(Sample.Name,'.4'), method.type == 'waterbottle')%>%
					group_by(Target.Name, Sample.Name)%>%
					distinct(Sample.Name, .keep_all=TRUE)%>%
					ungroup()%>%
				filter(copies.sampavg != 0)%>%
				tally() #33 

				options(pillar.sigfig = 5)
				sumFish.fM <- fM.techrepspooled.thatdetected%>%
						filter(Target.Name == c('Engraulis','Scomber'))%>%
						summarise(mean.fish = mean(copies.sampavg))
				sumShark.fM <- fM.techrepspooled.thatdetected%>%
						filter(Target.Name == 'Prionace')%>%
						summarise(mean.fish = mean(copies.sampavg))

	## how many metaprobes done in buckets - assume all on the Falmouth Harbour Commission boats. 
		bucketsM <- fieldsamples %>% 
				filter(method.type == 'metaprobe', vessel == 'TIGERLILY')%>%
				dplyr::select(sampling.date, Sample.Name,  dnaCont)%>%
				distinct()

#########
## - qPCR results - standard curve test results
#########

	neb <- read_excel('EDNA/data_edna/qPCRresults/standard_curve_equations_qPCR_2023species.xlsx', sheet = 'Sheet1', range = 'A1:I8',.name_repair = 'universal', col_types = c('text','text','numeric','numeric','numeric','numeric','date','numeric','numeric'))%>%
		mutate(dateofassay=as_date(dateofassay))%>%
		filter(year(dateofassay) == 2024) 
	neb

	neb.table <- neb %>% 
		dplyr::select(-sp)%>%
		flextable()%>%
		autofit()%>%
		theme_zebra()

		 save_as_docx(neb.table, path = 'EDNA/data_edna/qPCRresults/cornwallednaspecies_standardcurvetestresults_2024.docx') 
		 save_as_image(neb.table, 'qPCRresults/cornwallednaspecies_standardcurvetestresults_2024.png', webshot = 'webshot2')


#########
## - Comparing methods - results summary table (new Oct 2024)
#########
## organised by taxa (Fish, Shark)
## rows for # of non-0 detections per method, and mean copy #, by taxa, and total

# non-zero amplifications, tallied by method and taxa
	
    taxa <- fieldsamples %>%
    	mutate(taxa = as.character(case_when(Target.Name == 'Engraulis' ~ 'Fish', Target.Name == 'Scomber' ~ 'Fish',Target.Name == 'Prionace' ~ 'Shark', Target.Name == 'Alopias' ~ 'Shark')))%>%
  		mutate(date = ymd(sampling.date))%>%
  		as_tibble()%>% dplyr::select('Assay.Role','Target.Name','Sample.Name', 'eventID', 'method.type', starts_with('copies.'), 'testID', 'Cq','reliable', 'loq_check', 'taxa')%>%as_tibble()
  		taxa

   	t.taxa <- taxa %>%
			filter(!str_ends(Sample.Name,'.4'))%>%
			group_by(method.type,taxa)%>%
        tally(copies.techrepavg != 0)%>%
        mutate(n = n/3)%>%
        rename('Detections (count)' = n,Taxa = taxa, Method = method.type) # number of non-0 amplifications of Sampling Replicates (i.e. 2.1 or M5.2), by method by taxa 

    m.taxa <- taxa %>%
    	dplyr::select(method.type, Sample.Name, taxa, Target.Name, copies.sampavg)%>%
    	filter(!str_ends(Sample.Name,'.4'), copies.sampavg != 0)%>%
			group_by(Target.Name, Sample.Name, method.type)%>%
			distinct(Sample.Name, method.type, taxa, .keep_all=TRUE)%>%
			ungroup()%>%
			group_by(method.type, taxa)%>%
      rename('Taxa' = 'taxa', 'Method' = 'method.type')%>%
      summarise('Mean Copy No.' = mean(copies.sampavg))%>%
      left_join(t.taxa, by = c('Taxa','Method'))%>%
      dplyr::select(Method, Taxa,'Detections (count)','Mean Copy No.')
     m.taxa # mean copies (all amplifications, with 0s) by method by taxa 


    taxaSUM_table <- m.taxa %>%	flextable()%>%
		    theme_alafoli()%>%
		    align(align = 'center', part = 'all')%>%
		    fontsize(size = 10, part = 'all')%>%
		    autofit()%>%
		    bg(i = ~ Method == 'Metaprobe', bg = '#FFFFFF', part = 'body')%>%
		    bg(i = ~ Method == 'Water Bottle', bg = '#EFEFEF', part = 'body')
    taxaSUM_table
   
  save_as_image(taxaSUM_table, 'EDNA/data_edna/qPCRresults/figures_and_tables/mainmethods_results_table_dettCount_MeanCopy.png', webshot = 'webshot2')
  save_as_docx(taxaSUM_table, path = 'EDNA/data_edna/qPCRresults/figures_and_tables/mainmethods_results_table_dettCount_MeanCopy.docx')



#########
## - Comparing methods - concentration over time
#########
  
  d <- fieldsamples %>% distinct(Sample.Name, .keep_all = TRUE)%>%
  		mutate(date = ymd(sampling.date)) # THere is only one concentration value per Sampling replicate so we don't need every row, just one per. (n= 101)
  	head(d)

  dnacont_overtime<- ggplot(d, aes(date,dnaCont, group = method.type, pch = method.type, col = method.type, fill = method.type))+
   	geom_point()+
    geom_smooth(span = 3, se = TRUE, level = 0.95, alpha=0.3)+
 	scale_color_manual(labels = c('Metaprobe', 'Water Bottle'), values=c('#DAA507','#8EC7D2'))+
    scale_fill_manual(labels = c('Metaprobe', 'Water Bottle'), values=c('#DAA507','#8EC7D2'))+
    scale_shape_manual(labels = c('Metaprobe', 'Water Bottle'), values = c(19,17))+
    xlab('Sampling Date')+ 
    ylab('Nanodrop Concentration')+
    theme_bw()+
    theme(plot.title = element_text(size=10, face='italic'), legend.position = 'bottom')+
    labs(fill="Method", col= "Method", pch = "Method")+
    scale_x_date(date_breaks = 'months', date_labels = '%b-%y')

    dnacont_overtime

    ggsave(dnacont_overtime, file = 'EDNA/data_edna/figures_and_tables/comparingmethods/dnaCont_overtime_bymethod_ALlspecies.png', device = 'png', units = 'in', height = 5, width = 4.5, dpi = 550)


#########
## - qPCR results - amplification plots, by species
#########
  
  ## load data for results and amplifications, join parts to provide Sample.Name and Task
	eng1 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/05062024-KRESSLER-ENGRAULIS-ASSAY1.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp1 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/05062024-KRESSLER-ENGRAULIS-ASSAY1.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., eng1%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')


	eng2 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/05062024-KRESSLER-ENGRAULIS-ASSAY2.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp2 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/05062024-KRESSLER-ENGRAULIS-ASSAY2.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., eng2%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	eng3 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/07062024-KRESSLER-ENGRAULIS-ASSAY3.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp3 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/07062024-KRESSLER-ENGRAULIS-ASSAY3.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., eng3%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	

	sco1 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/07062024-KRESSLER-SCOMBER-ASSAY4.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp4 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/07062024-KRESSLER-SCOMBER-ASSAY4.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., sco1%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')


	sco2 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/10062024-KRESSLER-SCOMBER-ASSAY5.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp5 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/10062024-KRESSLER-SCOMBER-ASSAY5.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., sco2%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	sco3 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/11062024-KRESSLER-SCOMBER-ASSAY6.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp6 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/11062024-KRESSLER-SCOMBER-ASSAY6.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., sco3%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	
	prio1 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/10062024-KRESSLER-PRIONACE-ASSAY7.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp7 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/10062024-KRESSLER-PRIONACE-ASSAY7.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., prio1%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')


	prio2 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-PRIONACE-ASSAY8.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp8 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-PRIONACE-ASSAY8.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., prio2%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	prio3 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-PRIONACE-ASSAY9.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp9 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-PRIONACE-ASSAY9.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., prio3%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	
	alo1 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/10062024-KRESSLER-ALOPIAS-ASSAY10.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp10 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/10062024-KRESSLER-ALOPIAS-ASSAY10.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., alo1%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')

	alo2 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-ALOPIAS-ASSAY11.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp11 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-ALOPIAS-ASSAY11.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., alo2%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	alo3 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-ALOPIAS-ASSAY12.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp12 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/12062024-KRESSLER-ALOPIAS-ASSAY12.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., alo3%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	
	combo1 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/14062024-KRESSLER-MIXED-ASSAY17.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp13 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/14062024-KRESSLER-MIXED-ASSAY17.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., combo1%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	
	combo2 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/14062024-KRESSLER-MIXED-ASSAY18.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp14 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/14062024-KRESSLER-MIXED-ASSAY18.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
	left_join(., combo2%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
	
	combo3 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/14062024-KRESSLER-MIXED-ASSAY19.xlsx', sheet = 'Results',range = 'A41:L137', .name_repair = 'universal', col_types=c('numeric','text','text', 'text','text','text','text','text','text','numeric','numeric','numeric'))

	amp15 <- read_excel('EDNA/data_edna/qPCRresults/ESI_assays_spring2024/14062024-KRESSLER-MIXED-ASSAY19.xlsx', sheet = 'Amplification Data',range = 'A41:E3881', .name_repair = 'universal', col_types=c('numeric', 'numeric', 'text', 'numeric', 'numeric'))%>%
		left_join(., combo3%>%dplyr::select(Well, Sample.Name, Task), by = 'Well')
	
  ## bind_rows of amplification data, filter for only 'Unknown'/Field samples and controls
	
	amps <- bind_rows(amp1,amp2,amp3,amp4,amp5,amp6,amp7,amp8,amp9,amp10,amp11,amp12,amp13,amp14,amp15, .id = 'assay')%>% 
		mutate(assay = as.numeric(assay))%>%
		filter(Task == 'UNKNOWN')
  
  ## plot & save

	amps.samples.byassay <- ggplot(amps, aes(x = Cycle, y = Delta.Rn, col = Sample.Name))+
	  geom_smooth(span = 0.3, method = 'gam', se = FALSE, lwd = 0.4) +
	  theme_bw() +
	  theme(legend.position = 'none')+
	  scale_colour_viridis_d()+
	  facet_wrap(~assay, scales = 'free', dir = 'h', labeller = labeller(assay = c(
	  	'1' = 'Assay 1, all E. encrasicolus', 
	  	'2' = 'Assay 2, all E. encrasicolus',
	  	'3' = 'Assay 3, all E. encrasicolus',
	  	'4' = 'Assay 4, all S. scombrus',
	  	'5' = 'Assay 5, all S. scombrus',
	  	'6' = 'Assay 6, all S. scombrus',
	  	'7' = 'Assay 7, all P. glauca',
	  	'8' = 'Assay 8, all P. glauca',
	  	'9' = 'Assay 9, all P. glauca',
	  	'10' = 'Assay 10, all A. vulpinas',
	  	'11' = 'Assay 11, all A. vulpinas',
	  	'12' = 'Assay 12, all A. vulpinas',
	  	'13' = 'Assay 13, combination\n\ of species',
	  	'14' = 'Assay 14, combination\n\ of species',
	  	'15' = 'Assay 15, combination\n\ of species'
	  	)))+
      theme(strip.text = element_text(face = "italic"),strip.background = element_rect(fill = NA,colour = NA),plot.title = element_text(size=10, face='italic'))
	ggsave(amps.samples.byassay, file = 'EDNA/data_edna/figures_and_tables/fieldsample_andcontrols_Amplifications_by_assay.png', device = 'png', units = 'in', height = 8, width = 11, dpi = 850)






#########
## - Comparing methods - Copies over time: all, fish grouped, sharks grouped
#########

   	fs <- fieldsamples %>% 
				dplyr::select('Target.Name','Sample.Name', 'eventID', 'method.type', starts_with('copies.'), 'testID',sampling.date)%>%
				as_tibble()%>% 
				filter(!str_ends(Sample.Name,'.4'))

		fs.repspooled <- fs %>%
				group_by(Target.Name, Sample.Name)%>%
				distinct()%>%
				ungroup()%>%
				dplyr::select(-copies.techrepavg)	

    taxa <- fs.repspooled %>%
    	mutate(taxa = as.character(case_when(Target.Name == 'Engraulis' ~ 'Fish', Target.Name == 'Scomber' ~ 'Fish',Target.Name == 'Prionace' ~ 'Shark', Target.Name == 'Alopias' ~ 'Shark')))%>%
  		mutate(date = ymd(sampling.date))%>%
  		as_tibble()
  	taxa

  	taxa%>%filter(method.type == 'waterbottle', copies.sampavg != 0, taxa == 'Shark')

	
			data.segments <- fs %>% 
					dplyr::select('Target.Name','Sample.Name', 'eventID', 'method.type',copies.sampavg)%>%
					group_by(Target.Name,method.type,eventID)%>%
					summarise(sum_copy = sum(copies.sampavg))%>%	# one row = sum copy number of all sampling replicates for one species within one method within each sampling location, labelled by species target and sample name
					ungroup()%>%
					arrange(Target.Name, method.type) %>% 
	      	pivot_wider(names_from = method.type, names_sort = TRUE, values_from = sum_copy)%>%
	      	mutate(metaprobe = replace_na(metaprobe,0), waterbottle = replace_na(waterbottle,0))%>%
	      	group_by(eventID, Target.Name)%>%
	      	filter(Target.Name != 'Alopias') ## one row per sampling event (e.g. it's the sum of copies from 4.1, 4.2 and 4.3) that way you can compare the water bottle at location X to the metaprobe at location X

			data.segments%>%filter(eventID == '13092023-R-A') # check
			data.segments%>%filter(waterbottle != 0)

		  segments <-  ggplot(data.segments, aes(x = 'metaprobe', xend = 'waterbottle', y = log(metaprobe+1), yend = log(waterbottle+1), col = Target.Name,  group = eventID))+
		      geom_segment(position = position_jitter(width = 0, 0.05), lwd = .85,key_glyph = "abline")+
		      scale_color_manual(values = c( '#799ecb', '#85cb7c', '#003a78'), labels = c( 'E. encrasicolus','P. glauca','S.scombrus'))+
		      scale_x_discrete(labels = c('Metaprobe', 'Water Bottle'))+ 
	  			scale_y_continuous(limits = c(0, 8), oob = scales::squish)+	
		      theme_bw()+
		      theme(legend.position = 'bottom',legend.text = element_text(face='italic'))+
		      ylab(NULL)+
		      xlab(NULL)+
		      labs(col= "Species")+
		      guides(color = guide_legend(override.aes=list(size = 1.5)))
		    
		    # ggsave(segments, file = 'EDNA/data_edna/figures_and_tables/comparingmethods/segments_SUM_copies_samplingrepsPOOLED_byEventID.png', device = 'png', units = 'in', height = 5, width = 6, dpi = 800)

		  ## pull the numbers on the non-zero occurrences. Scomber and P glauca detections.
		      bingos <- data.segments %>%
		      							filter(metaprobe != 0 & waterbottle != 0)
		      bingos %>%
		      	flextable()%>%
		      	theme_zebra()

		      fs %>%
		      	filter(eventID == '13092023-R-A' & Target.Name == 'Prionace')
		      fs %>%
		      	filter(eventID == '15082023-R-B' & Target.Name == 'Scomber')


			## New figure 3 - need to remake the fish and shark individually because currently the three panels are made with a facet wrap. Then we'll patchwork them together.
			    # segments 
		    	plot4 <- segments +
		    					ggtitle("Samples' Similarity")+
 						  	  theme(plot.title = element_text(size=10, face='italic'), legend.text = element_text(face='italic'))

			    # 'all' is fine as above
			    	plot1 <- copies_time_allspp +
			    			theme(legend.position = 'none')+
		    				xlab(NULL)

			    # FISH
						plot2 <- ggplot(taxa%>%filter(taxa =='Fish'), aes(date,log(copies.sampavg+1), pch = method.type,group = method.type, col = method.type, fill = method.type))+ 
									geom_smooth(span = 2, se = TRUE, level = 0.95, alpha=0.3)+
						      scale_color_manual(labels = c('Metaprobe', 'Water Bottle'),values=c('#DAA507','#8EC7D2'))+
						      scale_fill_manual(labels = c('Metaprobe', 'Water Bottle'),values=c('#DAA507','#8EC7D2'))+
				      		scale_shape_manual(labels = c('Metaprobe', 'Water Bottle'), values = c(19,17))+
						      geom_point()+
						      theme_bw()+
						      xlab('Sampling Date')+ 
						      ylab(NULL)+
						      guides(fill="none", col= "none", pch = 'none')+
							    scale_x_date(date_breaks = 'months', date_labels = '%b-%y')+
 						  	  ggtitle('Fish')+
 						  	  theme(plot.title = element_text(size=10, face='italic'),legend.position = 'none')


			    # SHARK
						plot3 <- ggplot(taxa%>%filter(taxa =='Shark'), aes(date,log(copies.sampavg+1), pch = method.type,group = method.type, col = method.type, fill = method.type))+ 
									geom_smooth(span = 2, se = TRUE, level = 0.95, alpha=0.3)+
						      scale_color_manual(labels = c('Metaprobe', 'Water Bottle'),values=c('#DAA507','#8EC7D2'))+
						      scale_fill_manual(labels = c('Metaprobe', 'Water Bottle'),values=c('#DAA507','#8EC7D2'))+
				      		scale_shape_manual(labels = c('Metaprobe', 'Water Bottle'), values = c(19,17))+
						      geom_point()+
						      theme_bw()+
						      xlab('Sampling Date')+ 
						      ylab('Copies (log + 1)')+
						      guides(fill="none", col= "none", pch = 'none')+
							    scale_x_date(date_breaks = 'months', date_labels = '%b-%y')+
 						  	  ggtitle('Shark')+
 						  	  theme(plot.title = element_text(size=10, face='italic'))

			    # Patchwork together
						figure3<- plot1 + plot2 + plot3 + plot4 + plot_layout(guides = 'collect') & theme(legend.position = 'bottom', text = element_text(size = 10))
		    		
		    		ggsave(figure3, file = 'EDNA/data_edna/figures_and_tables/comparingmethods/figure3_aug25_copiesbyTaxa_and_similarity_at_SampEvent.png', device = 'png', units = 'in', height = 7.75, width = 7.75, dpi = 800)



#########
## -  Test statistics: effect of method on copies over time for all species and taxon groups
#########

  
	## t-test between techrep copies and sample rep copies, grouped by method type. 
		## Testing for a significant variation between sampling replicates (the tech rep copies umber is the average of tech reps per smapling replicate, the sample rep copies is the sampling replicate average).
		## insignificant difference  = high similarity of replicates to the mean = agreement between replicates
		## significant difference = low similarity of replicates to the mean = higher variability between replicates of a sampling replicate

		data <- read.csv('EDNA/data_edna/qPCRresults/processedQPCRresults_cornwallspecies_june2024.csv')%>%
  			mutate(Sample.Name = as.factor(Sample.Name))%>%
  			as_tibble()
		data

		# grouping level = method.type 
		cor.test.methods<- data %>% 
		  nest(data = -method.type) %>%
		  mutate(cor=map(data,~cor.test(.$copies, .$copies.techrepavg, method = "kendall"))) %>%
		  mutate(tidied = map(cor, tidy)) %>% 
		  unnest(tidied) %>% 
		  select(-data, -cor)

		#FLigner-Killeen test assess the homogeneity of variances, with copies as the dependent variables and the interaction of Sample.Name and Method as the grouping factor. The Chi-Squared is the test statistic and the p-value indicates whetehr the variances are equal (n.s. p) or that the variances are not equal (p<0.05)
		# testing for where median copy number across technical replicates is not 0. 
		pacman::p_load(car)
		
		flig.data <- data%>%filter(copies.techrepavg !=0)
		flig.intx <- interaction(flig.data$Sample.Name, flig.data$method.type) # 202 unique levels
		flig.test2 <- fligner.test(copies ~ flig.intx, data = flig.data) # Chi-squared test statistc, 95.554, df = 57, p =0.0001 - the variances are not equal between groups within samples
		flig.test2
			# make a boxplot to see which methods variance is greater between samples
			flig.boxplot <- ggplot(flig.data%>%mutate(method.type = case_when(method.type == 'metaprobe'~'Metaprobe', method.type == 'waterbottle'~'Water Bottle')), aes(x = method.type, y=log(copies+0.01), fill = method.type))+
				geom_boxplot()+
				scale_fill_manual(values=c('#DAA507','#8EC7D2'))+
				theme_bw()+
				labs(x = 'Method', y = 'DNA yield of non-0 technical replicates (log)')+
				theme(axis.ticks.x = element_blank(),axis.text.x = element_blank(), axis.text = element_text(size = 18))+
				guides(fill = 'none')

			# Could we compare the difference in variance between methods within sampling events. (1) Calculate the within event method variance, then (2) run a t-test on the paired variances?
				replicate_var <- data %>%filter(copies.techrepavg !=0)%>% 
					group_by(eventID,method.type)%>%
					summarise(var_within = var(copies.techrepavg), .groups = "drop")
				var_wide <- replicate_var%>%
					pivot_wider(names_from = method.type, values_from = var_within) # one row per sampling event, can run the Levene test by row

				paired_wt <- wilcox.test(var_wide$metaprobe, var_wide$waterbottle, paired = TRUE)
				# V = 10, p-value = 0.005249
					# strong stat evidence for an effect of method on variance within sampling events.
					replicate_var %>% group_by(method.type) %>% summarise(mean = mean(var_within),
					  lower_95 = quantile(var_within, 0.025),
					  upper_95 = quantile(var_within, 0.975)) # this calculates the mean variance, whcih you can thjen slot into the sentence below. 

					# RESULT: Across sampling events, the within-event variance of DNA yield for Metaprobe samples is significantly different from Water Bottle samples (V = 10, p = 0.005): the metaprobe are more consistent samplers, i.e. lower variance within replicate measurements, than water bottles of the same water bodies (3.72 x 10^3, 95% CI = 0, 2.71 x 10^4; 6.67 x 10^16, 95% CI = 59.9, 6.50 x 10^17).


			ggsave(flig.boxplot, file = 'EDNA/data_edna/figures_and_tables/comparingmethods/boxplot_copies_bymethod_togowithFLigTest_whentechRepsareNOT0.png', device = 'png', units = 'in', height = 4.5, width = 4.5, dpi= 850)		
 
			# combine this boxplot with the bar plot of samples with detections 

			plot <- a.plot + flig.boxplot + plot_annotation(tag_levels = 'a')
		
			ggsave(plot, file = 'EDNA/data_edna/figures_and_tables/comparingmethods/test.png', device = 'png', units = 'in', height = 4.5, width = 8, dpi= 850)		


		 cor.test.methods.table <- cor.test.methods %>%
		 	dplyr::select(-method, -alternative)%>%
		 	mutate(p.value = case_when(p.value<0.001 ~ 'p<0.001', p.value>=0.001 ~ as.character(p.value)))%>%
		 	flextable() %>%
		    set_header_labels(method.type = 'Method', 'estimate' = 'Estimate', statistic = 'Statistic',p.value = 'p-value')%>%
		    theme_zebra()%>%
		    align(align = 'center', part = 'all')%>%
		    font(fontname = 'Arial', part = 'all')%>%
		    fontsize(size = 10, part = 'all')%>%
		    autofit()

		    save_as_image(cor.test.methods.table, 'EDNA/data_edna/figures_and_tables/cortest_methods_replicates_vs_sampRepMeans.png', webshot = 'webshot2')
  			save_as_docx(cor.test.methods.table, path = 'EDNA/data_edna/figures_and_tables/cortest_methods_replicates_vs_sampRepMeans.docx')

  		# t-test between means of methods 
  			t.test(data$copies, data$copies.techrepavg)
  		# anova (test of difference, F-stat)
  			pacman::p_load(rstatix)
  			data%>%
  				group_by(method.type)%>%
  				get_summary_stats(copies.techrepavg, type = 'mean_sd')
  			d.aov <- data %>% anova_test(copies ~ method.type)
#########
## -  Model Validation - glmers for method*taxa and soaktime
#########

  ypred1 <- as_tibble(predict(lm1))%>%rename(fitted = value)
	res1 <- as_tibble(residuals(lm1, type = 'pearson')) %>% rename(resid = value)
	diag1 <- bind_cols(ypred1, res1)
	n1 <- nrow(data)
	p <- length(fixef(lm1))+1
	r1 <-resid(lm1, type = 'pearson')
	Overdispersion <- sum(r1^2)/(n1-p)
	

	lm1.resid.fitted <- ggplot(data = diag1, aes(x = fitted, y = resid))+
		geom_point()+ 
		labs(subtitle = 'Residuals vs. Fitted', y = 'Residuals', x = 'Fitted')+
		theme_bw()
	lm1.hist.resid <- ggplot(data = res1, aes(x = resid))+ 
		geom_histogram(binwidth = 25000, fill = 'black')+ 
		theme_bw()+
		labs(subtitle = 'Residuals', y = 'Frequency', x = 'Residuals')
	qq1 <- ggplot(data=ypred1, aes(sample = fitted))+
	stat_qq(size=1,pch=21)+
	labs(subtitle = 'Quantile-Quantile plot',x='Theoretical Quantiles',y='Standardised Residuals')+
	stat_qq_line(linetype=2, col='red')+
	theme_bw()

	diagnostics1 <- lm1.resid.fitted+lm1.hist.resid+qq1


	######
	## - save

	ggsave(diagnostics1, file = 'EDNA/data_edna/figures_and_tables/glmer/diagnostics_glmer1_methodtype_copiestechrepavg.png', device = 'png', units = 'in', height = 3.5, width = 8.5, dpi = 450)
 


#########
## - costings 
#########


	cost <- read_excel('EDNA/ordering/costings2024.xlsx', sheet = 'ms_costings_24', range = 'A1:H6',.name_repair = 'universal')%>%dplyr::select(-notes)
	sums <- cost%>%
		group_by(method)%>%
		summarise(totalperunit = (sum(costperunit)),total = (sum(cost)))
	
	cost.flex <- cost %>%
		mutate(costperunit = round(costperunit, 2))%>%
		as_grouped_data(groups = 'method')%>%
			flextable()%>%
    set_header_labels(method = 'Method', item = 'Consumable', cost = 'Cost (£)', costperunit = 'Cost per \n\ sampling unit (£)', company = 'Supplier',itemcode = 'Item Code')%>%
    add_footer_lines()%>%
    theme_zebra()%>%
    align(align = 'center', part = 'all')%>%
    font(fontname = 'Arial', part = 'all')%>%
    fontsize(size = 10, part = 'all')%>%
    autofit()
  cost.flex

 
 save_as_docx(cost.flex, path =  'EDNA/data_edna/figures_and_tables/costings_samplingkit_2024.docx')

