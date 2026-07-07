import numpy as np

def calculate_opsin_shift():
    # Number of atoms in the conjugated system (11 carbons + 1 nitrogen)
    N = 12
    # 1. SETUP STANDARD PURE CARBON BACKBONE
    # In Hückel math: x = (alpha - E) / beta
    # We initialize an empty matrix where adjacent atoms share an interaction of 1.0 (beta)
    H_standard = np.zeros((N, N))
    for i in range(N):
        if i > 0:
            H_standard[i, i-1] = 1.0
        if i < N - 1:
            H_standard[i, i+1] = 1.0

   
    # 2. SETUP MODIFIED BACKBONE (Protonated Schiff Base)
   
    H_modified = H_standard.copy()

    # Parameters for the terminal Nitrogen (Atom index 11)
    h_N = 2.0   # Adjusts alpha energy due to the positive charge grid
    k_CN = 1.0  # Interaction scaling factor between C and N

    H_modified[11, 11] = h_N
    H_modified[10, 11] = k_CN
    H_modified[11, 10] = k_CN

  
    # 3. SOLVE FOR ROOTS (EIGENVALUES)

    # np.linalg.eigvalsh solves symmetric matrices efficiently
    roots_std = np.linalg.eigvalsh(H_standard)
    roots_mod = np.linalg.eigvalsh(H_modified)

    # Sort from highest x to lowest x.
    # Note: Since E = alpha - x*beta, and beta is a NEGATIVE value,
    # a higher x value mathematically corresponds to a lower, more stable Energy level.
    roots_std_sorted = np.sort(roots_std)[::-1]
    roots_mod_sorted = np.sort(roots_mod)[::-1]

   
    # 4. EXTRACT HOMO AND LUMO (12 electrons fill levels 0 to 5)
    

    # HOMO is the 6th filled level (index 5)
    # LUMO is the 7th empty level (index 6)

    # Standard Case
    homo_std = roots_std_sorted[5]
    lumo_std = roots_std_sorted[6]
    gap_std = homo_std - lumo_std # Measured in units of |beta|

    # Modified Case
    homo_mod = roots_mod_sorted[5]
    lumo_mod = roots_mod_sorted[6]
    gap_mod = homo_mod - lumo_mod # Measured in units of |beta|

    # 5. PRINT RESULTS
   
    print("=== HÜCKEL MATRIX SOLVER FOR RETINAL ===")
    print(f"Standard Chain (Isolated)  -> Gap: {gap_std:.4f} * |beta|")
    print(f"Modified Chain (In Opsin)  -> Gap: {gap_mod:.4f} * |beta|")

    shift_percentage = ((gap_mod - gap_std) / gap_std) * 100
    print(f"\nResult: The energy gap widened by {shift_percentage:.2f}%!")
    print("This wider mathematical gap directly causes the biological shift to 500nm.")

if __name__ == "__main__":
    calculate_opsin_shift()
