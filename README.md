# Assignment Problem Solver

This project contains a solution for an assignment problem involving Lagrange interpolation and base conversion.

## Files

- `solve.js` - Main JavaScript solution implementing Lagrange interpolation and base conversion
- `input1.json` - Sample input data for testing
- `input2.json` - Additional sample input data
- `json.hpp` - C++ JSON library header
- `main.exe` - Compiled executable (if applicable)

## Problem Description

The solution implements:
1. **Base Conversion**: Converting numbers from various bases (2-36) to BigInt
2. **Lagrange Interpolation**: Finding the constant term f(0) using Lagrange interpolation
3. **Fraction Arithmetic**: BigInt rational number operations for precise calculations
4. **Combination Generation**: Generating k-combinations for solving the assignment

## Usage

```bash
node solve.js
```

The program reads input from JSON files and processes the data according to the assignment requirements.

## Features

- BigInt arithmetic for handling large numbers
- Fraction class for precise rational arithmetic
- Base conversion support (bases 2-36)
- Lagrange interpolation at x=0
- Combination generation utilities
