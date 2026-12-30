import streamlit as st
import random
import math
import pandas as pd
import matplotlib.pyplot as plt

st.title("RNA World Astrobiology Simulator")

# -----------------------------
# USER INPUT
# -----------------------------

st.sidebar.header("Planet Environment")

temperature = st.sidebar.slider("Temperature (°C)", -50, 150, 25)
ph = st.sidebar.slider("pH", 0.0, 14.0, 2.0)
water = st.sidebar.slider("Water availability (L)", 0.0, 1000.0, 100.0)

carbon = st.sidebar.slider("Carbon (mol)", 0.0, 10.0, 1.0)
nitrogen = st.sidebar.slider("Nitrogen (mol)", 0.0, 10.0, 1.0)
phosphorus = st.sidebar.slider("Phosphorus (mol)", 0.0, 10.0, 1.0)
hydrogen = st.sidebar.slider("Hydrogen (mol)", 0.0, 10.0, 1.0)
oxygen = st.sidebar.slider("Oxygen (mol)", 0.0, 10.0, 1.0)

uv = st.sidebar.slider("UV radiation", 0.0, 10.0, 1.0)
ionizing = st.sidebar.slider("Ionizing radiation (W/m\u00b2)", 0.0, 1.0, 1.0)

space = st.sidebar.slider("Available space (max RNA molecules)", 100, 20000, 5000)
time = st.sidebar.slider("Time (hours)", 0, 72, 1)

seed = st.sidebar.number_input("Random seed", value=42, step=1)

random.seed(seed)
# -----------------------------
# INITIAL SEQUENCES
# -----------------------------

st.sidebar.header("Initial RNA Sequences")

sequence_input = st.sidebar.text_area(
    "Create your own RNA sequences separated by commas! By putting together 6 nucleotides (A, U, C, G) you can change the properties of your RNA molecules." \
    " Example:",
    "AUGCUA,AUGGGA,GGCAU"
)

initial_sequences = [s.strip().upper() for s in sequence_input.split(",") if s.strip()]
initial_sequences = [s for s in initial_sequences if all(base in "AUCG" for base in s)]

if not initial_sequences:
    st.error("Please enter at least one valid RNA sequence using only A, U, C, and G.")
    st.stop()

initial_population_size = st.sidebar.slider("Initial molecules", 10, 1000, 200)

# -----------------------------
# BIOPHYSICS FUNCTIONS
# -----------------------------

def temperature_factor(temp):

    optimum = 40
    width = 50

    return math.exp(-((temp - optimum) ** 2) / (2 * width ** 2))


def ph_factor(ph_value):
    optimum = 7
    width = 3

    return math.exp(-((ph_value - optimum) ** 2) / (2 * width ** 2))


def nutrient_factor(c, n, p, h, o):
    return min(c, n, p, h, o) / 5

def degradation_rate(temp, ph_value):

    base = 0.01
    temp_effect = max(0, (temp - 40)) * 0.002
    ph_effect = abs(ph_value - 7) * 0.005

    return min(1, base + temp_effect + ph_effect)


def mutation_rate(uv_value, ionizing_value):

    base = 0.01
    uv_effect = uv_value * 0.002
    ion_effect = ionizing_value * 0.003

    return base + uv_effect + ion_effect


# -----------------------------
# MUTATION ENGINE
# -----------------------------

bases = ["A", "U", "C", "G"]

def mutate(seq, rate):

    new_seq = ""

    i = 0
    while i < len(seq):

        if random.random() < rate:

            mutation_type = random.choice(["sub", "ins", "del"])

            if mutation_type == "sub":
                new_seq += random.choice(bases)
            elif mutation_type == "ins":
                new_seq += random.choice(bases)
                new_seq += seq[i]

            elif mutation_type == "del":
                i += 1
                continue

        else:
            new_seq += seq[i]

        i += 1

    return new_seq


# -----------------------------
# FITNESS MODEL
# -----------------------------

def fitness(seq):

    gc = (seq.count("G") + seq.count("C")) / max(len(seq), 1)

    stability = 1 - abs(gc - 0.5)

    return 0.5 + stability

# -----------------------------
# RUN SIMULATION
# -----------------------------

run_simulation = st.sidebar.button("Run simulation")

if run_simulation:
    random.seed(seed)

# -----------------------------
# INITIAL POPULATION
# -----------------------------

population = []

for _ in range(initial_population_size):

    seq = random.choice(initial_sequences)
    population.append(seq)


# -----------------------------
# SIMULATION
# -----------------------------
population = []

if run_simulation and len(population) > 0:
   
    pop_history = []
    mutation_history = []
    diversity_history = []

    for step in range(time):
        new_population = []

        rep_rate = (
            0.2
            * temperature_factor(temperature)
            * ph_factor(ph)
            * nutrient_factor(carbon, nitrogen, phosphorus, hydrogen, oxygen)
    )

    rep_rate *= random.uniform(0.8, 1.2)

    mut_rate = mutation_rate(uv, ionizing)
    deg_rate = degradation_rate(temperature, ph)

    mutations = 0

    for seq in population:
            
        # degradation
        if random.random() < deg_rate:
            continue

        new_population.append(seq)

        # replication
        if random.random() < rep_rate * fitness(seq):
            child = mutate(seq, mut_rate)
            if child != seq:
                mutations += 1

            new_population.append(child)
    
    # Limit population size
    if len(new_population) > space:
            new_population = random.sample(new_population, space)

    population = new_population

    pop_history.append(len(population))
    mutation_history.append(mutations)
    diversity_history.append(len(set(population)))

# -----------------------------
# RESULTS
# -----------------------------

    diversity = len(set(population))

    st.header("Simulation Results")
    col1, col2, col3 = st.columns(3)

    final_population = len(population)
    unique_sequences = len(set(population)) 
    avg_length = (
        int(sum(len(s) for s in population) / len(population))
        if population
        else 0
)

    col1.metric("Final population", final_population)
    col2.metric("Unique sequences", unique_sequences)
    col3.metric("Avg sequence length", avg_length)

    if not population:
        st.warning("All RNA molecules were lost under this conditions. Try adjusting the environment or initial sequences.")
        st.stop()

# -----------------------------
# GRAPH 1 Population
# -----------------------------

    fig1, ax1 = plt.subplots()
    ax1.plot(pop_history)
    ax1.set_xlabel("Time step")
    ax1.set_ylabel("RNA population")
    ax1.set_title("Population Over Time")
    st.pyplot(fig1)
# -----------------------------
# GRAPH 2 Mutations
# -----------------------------

    fig2, ax2 = plt.subplots()
    ax2.plot(mutation_history)
    ax2.set_xlabel("Time step")
    ax2.set_ylabel("Mutations per step")
    ax2.set_title("Mutations Over Time")
    st.pyplot(fig2)
# -----------------------------
# GRAPH 3 Diversity
# -----------------------------

    fig3, ax3 = plt.subplots()
    ax3.plot(diversity_history)
    ax3.set_xlabel("Time step")
    ax3.set_ylabel("Unique RNA sequences")
    ax3.set_title("Sequence Diversity Over Time")
    st.pyplot(fig3)

# -----------------------------
# TOP SEQUENCES TABLE
# -----------------------------

    counts = {}

    for seq in population:
        counts[seq] = counts.get(seq, 0) + 1
    
    top = sorted(counts.items(), key=lambda x: x[1], reverse=True)[:20]
    df = pd.DataFrame(top, columns=["RNA Sequence", "Count"])

    st.subheader("Dominant RNA Molecules")
    st.dataframe(df, use_container_width=True)

else:
    st.info("Adjust the parameters in the sidebar and click 'Run simulation' to see how RNA molecules evolve under different conditions!")
    st.info("Click run simulation")

import numpy as np

if run_simulation:

# -----------------------------
# GRAPH 4 Species Scatter
# -----------------------------

    st.subheader("RNA Individuals by Species")

# each unique RNA sequence = a species
species_list = list(set(population))
species_map = {seq: i for i, seq in enumerate(species_list)}

n_species = len(species_list)

# automatic colors
colors = plt.cm.tab20(range(max(n_species, 1)))

# features for scatter
x = [len(seq) for seq in population]  # RNA length
y = [(seq.count("G") + seq.count("C")) / max(len(seq),1) for seq in population]  # GC content

fig4, ax4 = plt.subplots()

# plot individuals grouped by species
for seq, specie_id in species_map.items():

    indices = [i for i, s in enumerate(population) if s == seq]

    ax4.scatter(
        [x[i] for i in indices],
        [y[i] for i in indices],
        color=colors[specie_id % len(colors)],
        label=f"Species {specie_id}",
        alpha=0.7
    )

ax4.set_xlabel("RNA Length")
ax4.set_ylabel("GC Content")
ax4.set_title("RNA Individuals and Emergent Species")

ax4.legend(loc="best", fontsize=8)

st.pyplot(fig4)