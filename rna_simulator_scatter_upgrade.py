
import streamlit as st
import random
import math
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

st.title("AstroRibogenesis")
st.subheader("RNA World Astrobiology Simulator")

st.markdown("""
Study the RNA replication and habitability in other planets by moving the slide bars 
to simulate other environments, in the **"Planet Environment"** section.
""")
    
# -----------------------------
# SAFE DEFAULT VARIABLES (prevents NameError)
# -----------------------------
population = []
pop_history = []
mutation_history = []
diversity_history = []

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
ionizing = st.sidebar.slider("Ionizing radiation (W/m²)", 0.0, 1.0, 1.0)

space = st.sidebar.slider("Available space (max RNA molecules)", 100, 20000, 5000)
time = st.sidebar.slider("Time (hours)", 0, 72, 24)

seed = st.sidebar.number_input("Random seed", value=42, step=1)
random.seed(seed)

# -----------------------------
# INITIAL SEQUENCES
# -----------------------------

st.sidebar.header("Initial RNA Sequences")

sequence_input = st.sidebar.text_area(
    "Enter RNA sequences separated by commas (A,U,C,G only):",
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

    # Create initial population
    population = []
    for _ in range(initial_population_size):
        population.append(random.choice(initial_sequences))

    pop_history = []
    mutation_history = []
    diversity_history = []

    # Simulation loop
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

            if random.random() < deg_rate:
                continue

            new_population.append(seq)

            if random.random() < rep_rate * fitness(seq):

                child = mutate(seq, mut_rate)

                if child != seq:
                    mutations += 1

                new_population.append(child)

        if len(new_population) > space:
            new_population = random.sample(new_population, space)

        population = new_population

        pop_history.append(len(population))
        mutation_history.append(mutations)
        diversity_history.append(len(set(population)))

# -----------------------------
# RESULTS
# -----------------------------

if run_simulation and pop_history:

    st.header("Simulation Results")

    col1, col2, col3 = st.columns(3)

    final_population = len(population)
    unique_sequences = len(set(population))
    avg_length = int(sum(len(s) for s in population) / len(population)) if population else 0

    col1.metric("Final population", final_population)
    col2.metric("Unique sequences", unique_sequences)
    col3.metric("Avg sequence length", avg_length)

# -----------------------------
# GRAPH 1 Population
# -----------------------------

    fig1, ax1 = plt.subplots()
    ax1.plot(pop_history)
    ax1.set_xlabel("Time step (hours)")
    ax1.set_ylabel("RNA population size")
    ax1.set_title("Population Over Time")
    st.pyplot(fig1)

# -----------------------------
# GRAPH 2 Mutations
# -----------------------------

    fig2, ax2 = plt.subplots()
    ax2.plot(mutation_history)
    ax2.set_xlabel("Time step (hours)")
    ax2.set_ylabel("Mutations per step")
    ax2.set_title("Mutations Over Time")
    st.pyplot(fig2)

# -----------------------------
# GRAPH 3 Diversity
# -----------------------------

    fig3, ax3 = plt.subplots()
    ax3.plot(diversity_history)
    ax3.set_xlabel("Time step (hours)")
    ax3.set_ylabel("Unique RNA sequences")
    ax3.set_title("Sequence Diversity Over Time")
    st.pyplot(fig3)

# -----------------------------
# GRAPH 4 Scatter (Individuals / Species)
# Inspired by evolutionary scatter representation
# -----------------------------

import numpy as np

st.subheader("RNA Individuals by Species")

# safety check
if len(population) > 0:

    # each unique RNA sequence = species
    species_list = list(set(population))
    species_map = {seq: i for i, seq in enumerate(species_list)}
    n_species = len(species_list)

    # automatically generate colors
    colors = plt.cm.tab20(np.linspace(0, 1, max(n_species, 1)))

    # phenotypic features
    x = np.array([len(seq) for seq in population])  # RNA length
    y = np.array([
        (seq.count("G") + seq.count("C")) / max(len(seq), 1)
        for seq in population
    ])  # GC content

    fig4, ax4 = plt.subplots()

    # plot individuals grouped by species
    for seq, specie_id in species_map.items():

        indices = [i for i, s in enumerate(population) if s == seq]

        ax4.scatter(
            x[indices],
            y[indices],
            color=colors[specie_id % len(colors)],
            label=f"Species {specie_id}",
            alpha=0.75
        )

    # evolutionary trend line
    if len(x) > 2:
        coef = np.polyfit(x, y, 1)
        trend = np.poly1d(coef)
        x_line = np.linspace(x.min(), x.max(), 100)
        ax4.plot(x_line, trend(x_line), linestyle="--", label="Trend")

    ax4.set_xlabel("RNA Length")
    ax4.set_ylabel("GC Content")
    ax4.set_title("RNA Species Distribution")

    # keep legend readable
    if n_species <= 20:
        ax4.legend(fontsize=8, loc="best")

    st.pyplot(fig4)

else:
    st.warning("No RNA molecules available to plot.")