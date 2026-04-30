import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

def create_plot():
    df = pd.read_csv('data/tripeptide_angles.csv')
    
    # Set the order based on teacher's image
    order = ['Tiny', 'Small', 'Intermediate', 'Large', 'Bulky']
    palette = {"Tiny": "#D3D3D3", "Small": "#F5DEB3", "Intermediate": "#FF8C00", "Large": "#FF4500", "Bulky": "#8B0000"}
    
    plt.figure(figsize=(12, 7))
    ax = plt.gca()
    ax.set_facecolor('#C0C0C0') # Grey background as requested
    
    for size in order:
        subset = df[df['size'] == size]
        sns.kdeplot(subset['angle'], label=size, color=palette[size], linewidth=2)

    plt.title(f"Tripeptide (XRX) in Helix (n = {len(df)})")
    plt.xlabel("Angle between adjacent C-alpha -> Centroid vectors [°]")
    plt.ylabel("Norm. Freq. [A.U.]")
    plt.legend()
    plt.grid(True, linestyle='--', alpha=0.6)
    plt.savefig('ss_profile_HHH_for_arg_with_valid_runs.png', dpi=300)

if __name__ == "__main__":
    create_plot()
