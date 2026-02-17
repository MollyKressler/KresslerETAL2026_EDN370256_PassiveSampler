## - Bayesian models for eDNA (2023 samples)


## created 5 July 2024
## by Molly M Kressler

########
## Load data  
########

pacman::p_load(sf,tidyverse,dplyr,ggplot2,flextable, modelsummary, readr, readxl, bayesplot, tidybayes, modelr, ggdist, nimble, MCMCvis, patchwork)

data <- read.csv('EDNA/data_edna/qPCRresults/processedQPCRresults_cornwallspecies_june2024.csv')%>%
	filter(NTC.Amplified == 0)%>%
	dplyr::select(-NTC.Amplified)%>%
		as_tibble()%>%  # remove data from tests where th enegatie lab control amplified. 
		mutate(taxa = as.character(case_when(Target.Name == 'Engraulis' ~ 'Fish', Target.Name == 'Scomber' ~ 'Fish',Target.Name == 'Prionace' ~ 'Shark', Target.Name == 'Alopias' ~ 'Shark')))%>%
		mutate(log10.copies = log(copies.sampavg+0.1),
			round.copies = as.numeric(round(copies.sampavg,0)),
			re.level = as.numeric(as.numeric(factor(eventID))),
			methodID = as.numeric(as.numeric(factor(method.type))),
			taxaID = as.numeric(as.numeric(factor(taxa))))%>%
		dplyr::select('eventID', 're.level', 'Sample.Name', 'Target.Name','taxa', 'method.type', 'methodID', 'taxaID', 'copies','copies.techrepavg','log10.copies', 'round.copies')%>%
		group_by(Sample.Name, Target.Name)%>%
		slice(1) # nrow = 373, We are interested in the median technical replicate value, there are three tech reps per Sample per Target. The median value has already been determiend and put into a column that is repeated across tech reps, so we just need to slice the top of each group (Sample + Target), to get the metadata and the median value. 
	data # waterbottles = 2, metaprobes = 1,fish = 1, shark = 2. Adjust these in constants as Bayes/nimble indexes from 0. 

########
## Data exploration 
########

	hist<- ggplot(data = data, aes(x =log10.copies, fill = Target.Name))+
		geom_histogram(position = 'dodge', bins = 5)+
	  	scale_fill_manual(values = c('#477939', '#799ecb', '#85cb7c', '#003a78'), labels = c('A. vulpinas', 'E. encrasicolus','P. glauca','S.scombrus'))+
		theme_bw()+
		labs(y = NULL, x = 'DNA yield (log10)')

	ggsave(hist, file = 'EDNA/data_edna/brms/figures/hist_bySpecies.png', device = 'png', units = 'in', height = 6, width = 6, dpi = 800)


########
## Nimble  models 
########
	# nimble model zlogNormal, method & taxa on copies, Dave Hudson. dependent on file: 'ZlogNormal_dist.R' written by Dave Hudson. 

	# trialing allowance for different detection probailities by method. Requires updates to priors for pz, a logit link probability for pz, and some updated initial values for the pz. We will also calculate the detection probabilities as derived parameters within the model.
	
		source("EDNA/eDNA_in_Cornish_blue_repo/ZlogNormal_dist.R")
		set.seed(11)
	
		modelcode_zlog <- nimbleCode({
		  # priors #
		  for(i in 1:E){
		    e[i] ~ dnorm(0, tau.re)
		    }
		  beta0 ~ dnorm(0, 1)
		  beta1 ~ dnorm(0, 1)
		  beta2 ~ dnorm(0, 1)
		  beta3 ~ dnorm(0, 1)
		  sdL ~ dexp(1)

		  # detection model (zero inflation component)
		  	alpha0 ~ dnorm(0,1) # intercept for zero-inflation
		  	alpha1 ~ dnorm(0,1)	# effect of method on zero-inflation
			  # prior when 'pz' is global mean:	pz ~ dunif(0, 1)

		  tau.re <- pow(sigma.re, -2)
		  sigma.re ~ dunif(0, 10)
		 
		  # likelihood #
		  for(i in 1:N){
		  	# method-specific zero-inflation probability (logit link)
		  	logit(pz[i]) <- alpha0 + alpha1*methodID[i]

		  	# zero-inflated lognirmal likelihood
		    Y[i] ~ dZlogNormal(pz[i], muL[i], sdL)

		    muL[i] <- beta0 + beta1 * taxaID[i] + 
		                          beta2 * methodID[i] + 
		                          beta3 * taxaID[i] * methodID[i] + 
		                          e[re[i]]
		 }
		 # derived parameters #
		 	# mean abundance/yield parameters 
             b0 <- exp(beta0) # method 0, taxa 0 - starting value against which others are compared: this is the population mean for metaprobe fish 
             b1 <- exp(beta0 + beta1) # method 1, taxa 0 - difference between metaprobe fish and wbt-fish, this is the effect of method
             b2 <- exp(beta0 + beta2) # method 0, taxa 1 - difference between metaprobe-fish and metaprobe-shark, this is the effect of taxa 
             b3 <- exp(beta0 + beta1 + beta2 + beta3) # method 1, taxa 1 - difference between meta-fish and wbt-shark, this is the effect of the interaction
             b4 <- exp(beta1 + beta3) # method 1, taxa 1 - difference between wbt-fish and wbt-shark, this is the effect of taxa for waterbottles
            
            # zero-inflation probabilities 
             pz_meta <- 1/(1 + exp(-(alpha0))) # detection prob for metaprobes
             pz_bottle <- 1/(1 + exp(-(alpha0 + alpha1))) # detection prob for water  bottles
            # detection probabilities 
             detect_method_meta <- 1 - pz_meta # detection prob for metaprobes
             detect_method_bottle <- 1 - pz_bottle # detection prob for water  bottles
		})
		
		fitZ.constants <- list(
			E = length(unique(data$re.level)), 
			N = nrow(data),
			methodID = data$methodID - 1, 
			taxaID = data$taxaID - 1,
			re = data$re.level)

		fitZ.data <- list(Y = data$copies.techrepavg)

		fitZ.init <- list(
			e = rnorm(15,0,1),
			beta0 = rnorm(1, 0, 1),
			beta1 = rnorm(1, 0, 1),
			beta2 = rnorm(1, 0, 1),
			beta3 = rnorm(1, 0, 1),
			sdL = rexp(1, 1),
			sigma.re = runif(1, 0, 10),
			alpha0 = 0,
			alpha1 = 0
			# pz = runif(1, 0, 1)
			)

		### compile
		model_fitZ<-nimbleModel(code=modelcode_zlog, 
		                          name="model_fitZ",
		                          data=fitZ.data, 
		                          constants = fitZ.constants,
		                          inits=fitZ.init) #define the model
		  
		model_fitZ$calculate()  # want this to be a number. Inf/-Inf or NA and you need to tweak something. 

		CmfZ<-compileNimble(model_fitZ) 
		confZ <- configureMCMC(model_fitZ, monitors = c('sigma.re', 'beta1','beta2', 'beta3', 'beta0', 'b1', 'b2', 'b3', 'b4', 'b0','alpha0','alpha1','detect_method_meta','detect_method_bottle', 'sdL'))#, onlySLICE = FALSE)
		# for global mean of pz tracing: confZ <- configureMCMC(model_fitZ, monitors = c('sigma.re', 'beta1','beta2', 'beta3', 'beta0', 'b1', 'b2', 'b3', 'b4', 'b0','pz', 'sdL'))#, onlySLICE = FALSE)
		MCMC_model_fitZ <- buildMCMC(confZ, na.rm = TRUE)
		ccMCMCZ <- compileNimble(MCMC_model_fitZ, project = model_fitZ)

		samplesZ <- runMCMC(ccMCMCZ,niter = 50000, nburnin = 12000,nchains = 3, samplesAsCodaMCMC = TRUE)

		MCMCsummary(samplesZ)		

		#saveRDS(samplesZ, 'EDNA/data_edna/nimble_outputs_modelobjects/ZinflatedPoissonLogNormal_eDNA_50kiter_12kburn_3c_july2024.RDS')
		
		# RDS for model with method specific detection probabilities 
		saveRDS(samplesZ, 'EDNA/data_edna/nimble_outputs_modelobjects/ZinflatedPoissonLogNormal_eDNA_50kiter_12kburn_3c_NOVEMBER2025_SPECIFICDETEPROBS.RDS')
	
########
## - Plots and Tables
#######

	# summary and caterpillars

		#samplesListZ <- readRDS('EDNA/data_edna/nimble_outputs_modelobjects/ZinflatedPoissonLogNormal_eDNA_50kiter_12kburn_3c_july2024.RDS')
		
		samplesListZ <- readRDS('EDNA/data_edna/nimble_outputs_modelobjects/ZinflatedPoissonLogNormal_eDNA_50kiter_12kburn_3c_NOVEMBER2025_SPECIFICDETEPROBS.RDS')

		draws <- samplesListZ %>%
			gather_draws(`b1`,`b2`, `b3`, `b4`, `b0`,`beta0`,`beta1`, `beta2`, `beta3`,)%>%
			median_hdi(.width = c(.95, .5)) # calculates the median and the 95% quantile interval for the parameter
		
		draws2 <- samplesListZ %>%
			gather_draws(`b1`,`b2`, `b3`, `b4`)%>%
			median_hdi(.width = c(.95, .5)) # calculates the median and the 95% quantile interval for the parameter

		caterpillars <- draws %>%
			filter(str_detect(.variable, 'eta'))%>%
			mutate(key = case_when(
			  .variable == 'beta1' ~ 'Taxa',        
			  .variable == 'beta2' ~ 'Method',     
			  .variable == 'beta3' ~ 'Interaction',
			  .variable == 'beta0' ~ 'Intercept'))%>%
			filter(key != 'Intercept')%>%
			mutate(key = fct_reorder(key,.value, .fun = 'median'))%>%
			ggplot(aes(y = key, x = .value, xmin = .lower, xmax = .upper))+
			geom_pointinterval()+
			geom_vline(xintercept=0,linetype=3)+
			theme_bw()+
			guides(col = 'none')+
			labs(x = 'Effect Size', y = NULL)
		caterpillars

		ggsave(caterpillars, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/caterpillars_modelZ_nov25.png', device = 'png', units = 'in', height = 4, width = 5, dpi = 1080)

		bayesplot_theme_set(theme_minimal(base_size = 8, base_family = "sans"))
		beta.traces <- mcmc_trace(samplesListZ, pars = c('beta0','beta1','beta2','beta3'))
		ggsave(beta.traces, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/betatraces_modelZ_nov25.png', device = 'png', units = 'in', height = 4, width = 5, dpi = 1080)

		summary_fitZ <- MCMCsummary(samplesListZ,round=3,pg0=TRUE,prob=c(0.05,0.95)) %>%
		      tibble::rownames_to_column()%>%
		      rename_with(str_to_title)%>%
		      rename(Parameter = Rowname)%>%
		      rename('% of posterior with \n\ same sign as estimate' = 'P>0', Estimate = 'Mean','lower'='5%',upper='95%')%>%
		      mutate(CI = paste0('[',lower,',',upper,']'),.after='Estimate')%>%
		      dplyr::select(-lower,-upper,-Sd)%>% 
		      flextable()%>%
		      theme_zebra()%>%
		      set_header_labels(rowname = 'Coefficient',SD='Sd')%>%
		      align(align = 'center', part = 'all')%>%
		      font(fontname = 'Arial', part = 'all')%>%
		      color(color='black',part='all')%>%
		      fontsize(size = 10, part = 'all')%>%
		      autofit()
		    summary_fitZ

		 save_as_image(summary_fitZ, path = 'EDNA/data_edna/figures_and_tables/nimble_outputs/mcmcsummary_modelZ_50kiter_12kburn_3c_nov25.png', webshot = 'webshot2')
		 save_as_docx(summary_fitZ, path = 'EDNA/data_edna/figures_and_tables/nimble_outputs/mcmcsummary_modelZ_50kiter_12kburn_3c_nov25.docx')

		maintext_fitZ <- MCMCsummary(samplesListZ,round=3,pg0=TRUE,prob=c(0.05,0.95)) %>%
		      tibble::rownames_to_column()%>%
		      rename_with(str_to_title)%>%
		      rename(Parameter = Rowname)%>%
			mutate(Parameter = case_when(
			  Parameter == 'beta1' ~ 'Taxa',        
			  Parameter == 'beta2' ~ 'Method',     
			  Parameter == 'beta3' ~ 'Interaction',
			  Parameter == 'beta0' ~ 'Intercept'))%>%
			filter(!is.na(Parameter))%>%
		      rename('pg0'='P>0')%>%
		      mutate(pg00 = case_when(Mean >= 0 ~ as.numeric(pg0), Mean < 0 ~ 1-as.numeric(pg0), .default = as.numeric(pg0)))%>%
		      rename('Prop. of posterior with \n\ same sign as estimate' = 'pg00', Estimate = 'Mean','lower'='5%',upper='95%')%>%
		      mutate(CI = paste0('[',lower,',',upper,']'),.after='Estimate')%>%
		      dplyr::select(-lower,-upper,-Sd, -pg0)%>%
		      arrange(-Estimate)%>%
		      flextable()%>%
		      theme_zebra()%>%
		      align(align = 'center', part = 'all')%>%
		      font(fontname = 'Arial', part = 'all')%>%
		      color(color='black',part='all')%>%
		      fontsize(size = 10, part = 'all')%>%
		      autofit()
		   maintext_fitZ
		 save_as_image(maintext_fitZ, path = 'EDNA/data_edna/figures_and_tables/nimble_outputs/plainlanguageParameter_mcmcsummary_modelZ_50kiter_12kburn_3c_NOV25.png', webshot = 'webshot2')
		 save_as_docx(maintext_fitZ, path = 'EDNA/data_edna/figures_and_tables/nimble_outputs/plainlanguageParameter_mcmcsummary_modelZ_50kiter_12kburn_3c_NOV25.docx')


	# plot median estimates for effects 
		draws3 <- samplesListZ %>%
			gather_draws(`b0`,`b1`,`b2`, `b3`, `b4`)%>%
			median_hdi(.width = c(.5,.95))%>%
			mutate(key = case_when(.variable == 'b0' ~ 'M-F', .variable == 'b1' ~ 'W-F', .variable == 'b2' ~ 'M-S', .variable == 'b4' ~ 'W-S', .variable == 'b3' ~ 'Intx'))
		inter = as.numeric(draws3%>%filter(key == 'Intercept')%>%dplyr::select(.value))
		post <- draws3 %>%
			filter(key != 'Intx') # summary


		spread2 <- samplesListZ %>%
			spread_draws(`b0`,`b1`,`b2`, `b3`, `b4`)%>%
			pivot_longer(cols = c(`b0`,`b1`,`b2`, `b3`, `b4`), names_to = 'var', values_to = 'value')%>%
			mutate(key = case_when(var == 'b0' ~ 'M-F', var == 'b1' ~ 'W-F', var == 'b2' ~ 'M-S', var == 'b4' ~ 'W-S', var == 'b3' ~ 'Intx'),
				plot.order = case_when(var == 'b0' ~ 2, var == 'b1' ~ 1, var == 'b2' ~ 4, var == 'b4' ~ 3, var == 'b3' ~ 5
					))
		spread2 <- samplesListZ %>%
		  spread_draws(`b0`,`b1`,`b2`,`b3`) %>%
		  pivot_longer(cols = c(`b0`,`b1`,`b2`,`b3`),
		               names_to = 'var', values_to = 'value') %>%
		  mutate(key = case_when(
		           var == 'b0' ~ 'M-F',
		           var == 'b1' ~ 'W-F',
		           var == 'b2' ~ 'M-S',
		           var == 'b3' ~ 'W-S'),
		         plot.order = case_when(
		           var == 'b0' ~ 1,
		           var == 'b1' ~ 2,
		           var == 'b2' ~ 3,
		           var == 'b3' ~ 4))


		condition.means2 <- ggplot(data = post2, aes(y = value, x = reorder(key, plot.order))) +
		  stat_interval(
		    geom = 'interval',
		    .width = c(.5, .8, .95),
		    point_interval = 'median_hdi',
		    orientation = 'vertical',
		    width = 0.9,
		    stars = TRUE
		  ) +
		  scale_color_grey(guide = NULL, start = 0.75, end = .15) +
		  stat_summary(
		    fun = "median",
		    geom = "segment",
		    mapping = aes(xend = ..x.. - 0.1, yend = ..y..),
		    size = 1
		  ) +
		  stat_summary(
		    fun = "median",
		    geom = "segment",
		    mapping = aes(xend = ..x.. + 0.1, yend = ..y..),
		    size = 1
		  ) +
		  geom_hline(yintercept = lines$median[1], linetype = 2, col = '#DAA507') +
		  geom_hline(yintercept = lines$median[2], linetype = 2, col = '#8EC7D2') +
		  theme_bw() +
		  labs(y = 'DNA yield', x = 'Condition', color = NULL)


		ggsave(condition.means2, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/condition_means_CIsinBlue_medianLines_modelZ_nov25.png', device = 'png', units = 'in', height = 4, width = 5, dpi = 1080)


		pairwise.posterior.comparisons <- spread2 %>%
			compare_levels(mean, by = var)%>%
			ggplot(aes(x=mean,y = var))+
		 	stat_halfeye(.width = c(.5,.95), fill = 'lightblue2')+
		 	geom_vline(xintercept = 0, linetype = 2, lwd= 0.25)+
		 	theme_bw()+
		 	theme(panel.grid = element_blank())+
		 	labs(y = 'Pairs', x = 'Posteriors')

		ggsave(pairwise.posterior.comparisons, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/pairwise_posterior_comparisons_means_modelZ_july2024.png', device = 'png', units = 'in', height = 4, width = 5, dpi = 1080)
 
		both <- caterpillars + pairwise.posterior.comparisons + plot_layout(widths = c(.75,1)) + plot_annotation(tag_levels = 'a')
		ggsave(both, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/cater_AND_pairwise_posterior_comparisons_modelZ_july2024.png', device = 'png', units = 'in', height = 4, width = 8, dpi = 850)


	### Figure 7 a & b 
		fig7 <- caterpillars + condition.means2 + plot_layout(widths = c(.75,1)) + plot_annotation(tag_levels = 'a')

		ggsave(fig7, file = 'towardschapters_PhD/assembling the thesis/chp4_fig7_cater_AND_conditionmeans_modelZ_july2024.png', device = 'png', units = 'in', height = 4, width = 8, dpi = 1080)


	## Stack with cbind and remake conditional posteriors plot for Method. Plot the 50s+80s %s, leave out the 95%. 

  		post_main_draws <- samplesListZ %>%
			spread_draws(`b0`,`b1`,`b2`, `b3`)%>%
			mutate(mean_metaprobe = (b0 + b2) / 2, 
			   mean_bottle    = (b1 + b3) / 2) %>%
			select(.draw, mean_metaprobe, mean_bottle) %>%
			pivot_longer(cols = c(mean_metaprobe, mean_bottle),
               names_to = "method",
               values_to = "value")%>%
			mutate(method = recode(method,
                         mean_metaprobe="Metaprobe",
                         mean_bottle="Water Bottle"))

		stacked_groupmeans <- ggplot(data = post_main_draws, aes(y = value, x = method))+
			stat_interval(geom = 'interval', .width = c(.5, .8), point_interval = 'median_hdi', orientation = 'vertical', width = 0.9)+
		 	scale_color_grey(guide = NULL, start = 0.75,end = .15)+
		 	stat_summary(fun="median", geom="segment", mapping=aes(xend=..x.. - 0.05, yend=..y..), size = 1)+
		 	stat_summary(fun="median", geom="segment", mapping=aes(xend=..x.. + 0.05, yend=..y..), size = 1)+
		 	theme_bw()+
		 	theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())+
		 	labs(y = 'Posterior DNA yield', x = NULL, color = NULL)
		
		ggsave(stacked_groupmeans, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/GlobalMeans_method_medianLines_modelZ_nov25.png', device = 'png', units = 'in', height = 4, width = 4, dpi = 1080)
		
		#ggsave(stacked_groupmeans, file = 'EDNA/data_edna/figures_and_tables/nimble_outputs/GlobalMeans_method_medianLines_modelZ_july2024_forposter.png', device = 'png', units = 'in', height = 3.5, width = 3.5, dpi = 1080)


		#### Descriptive statistics for stacked post-medians
		#by method
		post_main_draws %>%
			group_by(method)%>%
			summarise(median = median(value),
					  lower_95 = quantile(value, 0.025),
					  upper_95 = quantile(value, 0.975),)
			# Metaprob: 87.4, 95% CI [14.3, 274.]
			# Water bottle: 151, 95% CI [10.7, 1485]
		
		#by method and taxa
			post_intx_draws <- samplesListZ %>%
			  spread_draws(`b0`,`b1`,`b2`, `b3`) %>%
  			  pivot_longer(cols = starts_with("b"),
               names_to = "combo",
               values_to = "value") %>%
			  mutate(method = case_when(
			      combo %in% c("b0", "b2") ~ "Metaprobe",
			      combo %in% c("b1", "b3") ~ "Water Bottle"),
			    taxa = case_when(
			      combo %in% c("b0", "b1") ~ "Fish",
			      combo %in% c("b2", "b3") ~ "Shark")) %>%
			  group_by(method, taxa)%>%
			  summarise(median = median(value),
					  lower_95 = quantile(value, 0.025),
					  upper_95 = quantile(value, 0.975))%>%
			  flextable()

			# Metaprobe - Fish: 17.7, 95% CI [3.41, 75.8]
			# Metaprobe - Shark: 152, 95% CI [22.0, 503]
			# Water bottle - Fish: 28.3, 95% CI [2.8, 235]
			# Water bottle - Shark: 259, 95% CI [14.4, 2835.]
			  
		 save_as_image(post_intx_draws, path = 'EDNA/data_edna/figures_and_tables/nimble_outputs/param_interactions_mcmcsummary_modelZ_50kiter_12kburn_3c_NOV25.png', webshot = 'webshot2')
		 save_as_docx(post_intx_draws, path = 'EDNA/data_edna/figures_and_tables/nimble_outputs/param_interactions_mcmcsummary_modelZ_50kiter_12kburn_3c_NOV25.docx')



########
## - Detection Probability, that a non-zero arises from the detection process
#######
# IN Y[i] ~ dZlogNormal(pz, muL[i], sdL), pz = the probability that an observation is a structural zero — i.e. the sample truly had no detectable DNA.
	detect_probs_long <- samplesListZ %>%
		gather_draws(`detect_method_meta`, `detect_method_bottle`)%>%
		median_hdi(.width = c(.95,.5))%>%
		mutate(.variable = case_when(
			.variable == 'detect_method_bottle' ~ 'Water Bottle',
			.variable == 'detect_method_meta' ~ 'Metaprobe'	
		))%>%
		tibble()

	detect_prob_plot <- #

	detect_probs_long %>%
		ggplot(aes(col = .variable, fill = .variable, x = .variable, y = .value*100, ymax = .upper*100, ymin = .lower*100))+
		geom_pointinterval()+
	 	scale_color_manual(labels = c('Metaprobe', 'Water Bottle'), values=c('#DAA507','#8EC7D2'))+
	    scale_fill_manual(labels = c('Metaprobe', 'Water Bottle'), values=c('#DAA507','#8EC7D2'))+
    	ylab('Detection Probability (%)')+
		theme_bw()+
		theme(axis.title.x = element_blank(), legend.position = 'none',   panel.grid.major.x = element_blank())

		# Water bottles: 13.9%, 95% CI [0.097, 0.183]
		# Metaprobes: 5.56%, 95% CI [0.025, 0.092]


## add the figure side by side with figure 7. 















	