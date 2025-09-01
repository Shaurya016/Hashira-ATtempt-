import org.json.JSONObject;
import java.io.nio.file.Files;
import java.io.nio.file.Paths;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;

public class Main {

    public static void main(String[] args) throws Exception {
        // 1. Read and parse the JSON file
        String content = new String(Files.readAllBytes(Paths.get("testcase2.json")));
        JSONObject json = new JSONObject(content);

        JSONObject keys = json.getJSONObject("keys");
        int k = keys.getInt("k");
        int degree = k - 1;

        // 2. Extract the first k points (x, y)
        BigDecimal[][] points = new BigDecimal[k][2];
        for (int i = 0; i < k; i++) {
            String x_str = Integer.toString(i + 1);
            JSONObject rootData = json.getJSONObject(x_str);
            
            int base = Integer.parseInt(rootData.getString("base"));
            String valueStr = rootData.getString("value");
            
            // Convert value from given base to a BigInteger, then to BigDecimal
            BigInteger y_bigInt = new BigInteger(valueStr, base);

            points[i][0] = new BigDecimal(x_str); // x coordinate
            points[i][1] = new BigDecimal(y_bigInt); // y coordinate
        }

        // 3. Set up the augmented matrix for the system of linear equations
        // The matrix will be of size k x (k+1)
        BigDecimal[][] matrix = new BigDecimal[k][k + 1];

        for (int i = 0; i < k; i++) {
            BigDecimal x = points[i][0];
            BigDecimal y = points[i][1];
            for (int j = 0; j < k; j++) {
                // The columns represent powers from degree down to 0
                // e.g., x^m, x^(m-1), ..., x^1, x^0
                matrix[i][j] = x.pow(degree - j);
            }
            matrix[i][k] = y; // This is the 'Y' vector in the augmented matrix
        }
        
        // 4. Solve the system using Gaussian elimination
        BigDecimal[] coefficients = solve(matrix);

        // 5. Print the results
        System.out.println("Polynomial Degree (m): " + degree);
        System.out.println("Number of points used (k): " + k);
        System.out.println("------------------------------------");
        System.out.println("Calculated Coefficients (a_m to a_0):");
        for (int i = 0; i < coefficients.length; i++) {
            // Print integer value if it has no fractional part
            if (coefficients[i].stripTrailingZeros().scale() <= 0) {
                 System.out.println("a_" + (degree - i) + ": " + coefficients[i].toBigInteger());
            } else {
                 System.out.println("a_" + (degree - i) + ": " + coefficients[i]);
            }
        }
    }

    /**
     * Solves a system of linear equations using Gaussian elimination.
     * @param augmentedMatrix The augmented matrix [A|b] representing the system Ax = b.
     * @return An array containing the solution vector x.
     */
    public static BigDecimal[] solve(BigDecimal[][] augmentedMatrix) {
        int n = augmentedMatrix.length;

        for (int p = 0; p < n; p++) {
            // Find pivot row
            int max = p;
            for (int i = p + 1; i < n; i++) {
                if (augmentedMatrix[i][p].abs().compareTo(augmentedMatrix[max][p].abs()) > 0) {
                    max = i;
                }
            }
            // Swap rows
            BigDecimal[] temp = augmentedMatrix[p];
            augmentedMatrix[p] = augmentedMatrix[max];
            augmentedMatrix[max] = temp;

            // Singular or nearly singular
            if (augmentedMatrix[p][p].abs().compareTo(BigDecimal.valueOf(1e-10)) <= 0) {
                throw new ArithmeticException("Matrix is singular or nearly singular.");
            }

            // Pivot within A and b
            for (int i = p + 1; i < n; i++) {
                // Use a high precision for division
                BigDecimal alpha = augmentedMatrix[i][p].divide(augmentedMatrix[p][p], MathContext.DECIMAL128);
                for (int j = p; j <= n; j++) {
                    augmentedMatrix[i][j] = augmentedMatrix[i][j].subtract(alpha.multiply(augmentedMatrix[p][j]));
                }
            }
        }

        // Back substitution
        BigDecimal[] x = new BigDecimal[n];
        for (int i = n - 1; i >= 0; i--) {
            BigDecimal sum = BigDecimal.ZERO;
            for (int j = i + 1; j < n; j++) {
                sum = sum.add(augmentedMatrix[i][j].multiply(x[j]));
            }
            // Use a high precision for division
            x[i] = (augmentedMatrix[i][n].subtract(sum)).divide(augmentedMatrix[i][i], MathContext.DECIMAL128);
        }
        return x;
    }
}