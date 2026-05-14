

import java.util.Random;

public class DNAAlignment {
	    public static void main(String[] args) {

	        // mismatch penalty
	        int alpha = 1;

	        // gap penalty
	        int beta = 2;

	        System.out.println("\n~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~");
	        System.out.println(" DNA Sequence Alignment - Phase 2 ");
	        System.out.println(" Greedy and Dynamic Programming ");
	        System.out.println(" CSC311 Project");
	        System.out.println("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~");

	        // Long sequences: each DNA sequence is 15 bp or more
	        System.out.println("\nMain Sample Run: Long sequences 15 bp or more");
	        String mainSeq1 = "ACGTACGTTGCAACG";   // 15 bp
	        String mainSeq2 = "ACGTTACGTTACAACG"; // 16 bp
	        showAllAlgorithms(mainSeq1, mainSeq2, alpha, beta);

	        // Random case: randomly generated sequences 15 bp or more
	        System.out.println("\nRandom Case: Randomly generated long sequences");
	        String randomSeq1 = generateRandomDNA((int)(Math.random() * 6) + 15); // 15-20 bp
	        String randomSeq2 = generateRandomDNA((int)(Math.random() * 6) + 15); // 15-20 bp
	        showAllAlgorithms(randomSeq1, randomSeq2, alpha, beta);

	        // Short test sequences 5-10 bp to verify the algorithms
	        System.out.println("\nTest Case 1: Small sequences with one gap");
	        showAllAlgorithms("ACGTA", "ACTA", alpha, beta);

	        System.out.println("\nTest Case 2: Sequences with multiple mismatches");
	        showAllAlgorithms("TACGGA", "TAGCTA", alpha, beta);

	        System.out.println("\nTest Case 3: Single mismatch in the middle");
	        showAllAlgorithms("AGCTTA", "AGTTTA", alpha, beta);

	        // Edge case where greedy fails: greedy aligns all positions as mismatches,
	        // while DP inserts gaps to shift the alignment and reduce the total cost.
	        System.out.println("\nEdge Case: Greedy fails because it chooses the best immediate step only");
	        showAllAlgorithms("ACACACAC", "CACACACA", alpha, beta);

	        // Edge case: one sequence is empty
	        System.out.println("\nEdge Case 1: One sequence is empty");
	        showAllAlgorithms("", "ACG", alpha, beta);

	        // Edge case: perfect match
	        System.out.println("\nEdge Case 2: Perfect match");
	        showAllAlgorithms("G", "G", alpha, beta);

	        // Edge case: single mismatch
	        System.out.println("\nEdge Case 3: Single mismatch");
	        showAllAlgorithms("C", "T", alpha, beta);

	        // Edge case: completely different sequences
	        System.out.println("\nEdge Case 4: Completely different sequences");
	        showAllAlgorithms("AAAA", "GGGG", alpha, beta);

	        printComplexitySummary();

	        System.out.println("\nAll Phase 2 tests finished successfully.");
	    }

	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	    // This class stores the result of the alignment
	    static class AlignmentOutput {

	        int minCost; // stores the final alignment cost
	        String firstAligned; // aligned first DNA sequence
	        String secondAligned; // aligned second DNA sequence

	        // Constructor to initialize the alignment result
	        AlignmentOutput(int cost, String alignedSeq1, String alignedSeq2) {
	            this.minCost = cost;
	            this.firstAligned = alignedSeq1;
	            this.secondAligned = alignedSeq2;
	        }
	    }

	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	    // PHASE 2 - GREEDY ALGORITHM
	    // This method aligns the sequences from left to right.
	    // At each step, it chooses the option with the minimum immediate cost.
	    public static AlignmentOutput greedyAlignment(String seq1, String seq2, int alpha, int beta) {

	        int i = 0;
	        int j = 0;
	        int totalCost = 0;

	        StringBuilder alignedSeq1 = new StringBuilder();
	        StringBuilder alignedSeq2 = new StringBuilder();

	        while (i < seq1.length() || j < seq2.length()) {

	            // If the first sequence is finished, add gaps to it
	            if (i == seq1.length()) {
	                alignedSeq1.append('-');
	                alignedSeq2.append(seq2.charAt(j));
	                totalCost += beta;
	                j++;
	            }
	            // If the second sequence is finished, add gaps to it
	            else if (j == seq2.length()) {
	                alignedSeq1.append(seq1.charAt(i));
	                alignedSeq2.append('-');
	                totalCost += beta;
	                i++;
	            }
	            else {
	                char base1 = seq1.charAt(i);
	                char base2 = seq2.charAt(j);

	                int alignCost = (base1 == base2) ? 0 : alpha;
	                int gapSeq2Cost = beta;
	                int gapSeq1Cost = beta;

	                // Choose the smallest immediate cost.
	                // Tie-breaking order: align both, then gap in second, then gap in first.
	                if (alignCost <= gapSeq2Cost && alignCost <= gapSeq1Cost) {
	                    alignedSeq1.append(base1);
	                    alignedSeq2.append(base2);
	                    totalCost += alignCost;
	                    i++;
	                    j++;
	                }
	                else if (gapSeq2Cost <= gapSeq1Cost) {
	                    alignedSeq1.append(base1);
	                    alignedSeq2.append('-');
	                    totalCost += beta;
	                    i++;
	                }
	                else {
	                    alignedSeq1.append('-');
	                    alignedSeq2.append(base2);
	                    totalCost += beta;
	                    j++;
	                }
	            }
	        }

	        return new AlignmentOutput(totalCost, alignedSeq1.toString(), alignedSeq2.toString());
	    }

	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	    // PHASE 2 - DYNAMIC PROGRAMMING ALGORITHM
	    // dp[i][j] = minimum cost to align the first i bases of seq1
	    // with the first j bases of seq2.
	    public static AlignmentOutput dynamicProgrammingAlignment(String seq1, String seq2, int alpha, int beta) {

	        int n = seq1.length();
	        int m = seq2.length();

	        int[][] dp = new int[n + 1][m + 1];

	        // Base case: aligning seq1 prefix with an empty seq2 needs gaps in seq2
	        for (int i = 0; i <= n; i++) {
	            dp[i][0] = i * beta;
	        }

	        // Base case: aligning empty seq1 with seq2 prefix needs gaps in seq1
	        for (int j = 0; j <= m; j++) {
	            dp[0][j] = j * beta;
	        }

	        // Fill the DP table using the recurrence relation
	        for (int i = 1; i <= n; i++) {
	            for (int j = 1; j <= m; j++) {

	                int baseCost;
	                if (seq1.charAt(i - 1) == seq2.charAt(j - 1)) {
	                    baseCost = 0;
	                }
	                else {
	                    baseCost = alpha;
	                }

	                int alignCost = dp[i - 1][j - 1] + baseCost;
	                int gapSeq2Cost = dp[i - 1][j] + beta;
	                int gapSeq1Cost = dp[i][j - 1] + beta;

	                dp[i][j] = Math.min(alignCost, Math.min(gapSeq2Cost, gapSeq1Cost));
	            }
	        }

	        // Reconstruct the optimal alignment from the DP table
	        StringBuilder alignedSeq1 = new StringBuilder();
	        StringBuilder alignedSeq2 = new StringBuilder();

	        int i = n;
	        int j = m;

	        while (i > 0 || j > 0) {

	            if (i > 0 && j > 0) {
	                int baseCost;
	                if (seq1.charAt(i - 1) == seq2.charAt(j - 1)) {
	                    baseCost = 0;
	                }
	                else {
	                    baseCost = alpha;
	                }

	                if (dp[i][j] == dp[i - 1][j - 1] + baseCost) {
	                    alignedSeq1.append(seq1.charAt(i - 1));
	                    alignedSeq2.append(seq2.charAt(j - 1));
	                    i--;
	                    j--;
	                    continue;
	                }
	            }

	            if (i > 0 && dp[i][j] == dp[i - 1][j] + beta) {
	                alignedSeq1.append(seq1.charAt(i - 1));
	                alignedSeq2.append('-');
	                i--;
	            }
	            else {
	                alignedSeq1.append('-');
	                alignedSeq2.append(seq2.charAt(j - 1));
	                j--;
	            }
	        }

	        return new AlignmentOutput(
	                dp[n][m],
	                alignedSeq1.reverse().toString(),
	                alignedSeq2.reverse().toString()
	        );
	    }

	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	    // This method generates a random DNA sequence
	    public static String generateRandomDNA(int length) {
	        char[] bases = {'A', 'C', 'G', 'T'};
	        Random random = new Random();
	        StringBuilder dna = new StringBuilder();

	        for (int i = 0; i < length; i++) {
	            dna.append(bases[random.nextInt(4)]);
	        }

	        return dna.toString();
	    }

	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	    public static void showAllAlgorithms(String seq1, String seq2, int alpha, int beta) {

	        AlignmentOutput greedyOutput = greedyAlignment(seq1, seq2, alpha, beta);
	        AlignmentOutput dpOutput = dynamicProgrammingAlignment(seq1, seq2, alpha, beta);

	        System.out.println("---------------------------------------------------------------");
	        System.out.println("INPUT SEQUENCES:");
	        System.out.println("  Sequence 1: " + seq1 + "  (Length: " + seq1.length() + " bp)");
	        System.out.println("  Sequence 2: " + seq2 + "  (Length: " + seq2.length() + " bp)");

	        System.out.println("\nSCORING PARAMETERS:");
	        System.out.println("  Mismatch Cost (alpha): " + alpha);
	        System.out.println("  Gap Cost (beta): " + beta);

	        System.out.println("\nGREEDY ALIGNMENT:");
	        System.out.println("  " + greedyOutput.firstAligned);
	        System.out.println("  " + greedyOutput.secondAligned);
	        System.out.println("  Greedy Total Cost: " + greedyOutput.minCost);

	        System.out.println("\nDYNAMIC PROGRAMMING OPTIMAL ALIGNMENT:");
	        System.out.println("  " + dpOutput.firstAligned);
	        System.out.println("  " + dpOutput.secondAligned);
	        System.out.println("  DP Minimum Total Cost: " + dpOutput.minCost);

	        if (greedyOutput.minCost == dpOutput.minCost) {
	            System.out.println("\nComparison: Greedy reached the optimal cost in this case.");
	        }
	        else {
	            System.out.println("\nComparison: Greedy did NOT reach the optimal cost in this case.");
	            System.out.println("Reason: Greedy chooses the best immediate step, while DP checks subproblems globally.");
	        }

	        System.out.println("~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~");
	    }

	    //~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

	    public static void printComplexitySummary() {
	        System.out.println("\n====================== COMPLEXITY SUMMARY ======================");
	        System.out.println("Let n = length of Sequence 1 and m = length of Sequence 2.");
	        System.out.println("Greedy Best Time:  O(min(n, m)) when one sequence finishes early.");
	        System.out.println("Greedy Worst Time: O(n + m) because it scans the sequences from left to right.");
	        System.out.println("Greedy Space:      O(n + m) for storing the aligned output strings.");
	        System.out.println("DP Best Time:      O(n * m) because the DP table must be filled.");
	        System.out.println("DP Worst Time:     O(n * m) because every subproblem is computed once.");
	        System.out.println("DP Space:          O(n * m) for the DP table, plus O(n + m) for reconstruction.");
	        System.out.println("===============================================================");
	    }
	}
